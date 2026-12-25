"""Offline whole-exposure image-plane minimax vs pointwise fit.
Optimizes time-span geometry only; no device commands or claims of hardware feasibility.
"""
import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from concurrent.futures import ProcessPoolExecutor
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from astrotrack.joint_budget import rotate,support
from scripts.run_panasonic_l_catalog import PROFILES,predict
def evaluate(l,roi,dec,T):
 p=roi_grid(l['focal'],roi,7);test=roi_grid(l['focal'],roi,18)
 knots=np.linspace(-T/2,T/2,7);t=np.linspace(-T/2,T/2,601)
 q=predict(p,knots,l,dec);fit=[minimax(p,z) for z in q[[0,3,6]]]
 tr=np.stack([np.interp(knots,knots[[0,3,6]],[z[0][i] for z in fit]) for i in (0,1)],axis=-1)
 a=np.interp(knots,knots[[0,3,6]],np.unwrap([z[1] for z in fit]))
 base=sensor_coordinates(q,tr,a);r=base-p
 dirs=np.column_stack((np.cos(np.arange(16)*np.pi/16),np.sin(np.arange(16)*np.pi/16)))
 R=max(np.linalg.norm(p,axis=1));k=len(knots);n=len(p);nd=len(dirs);off=3*k;end=off+n*nd
 # One lower envelope variable per star/direction and shared trail width.
 ii=[];jj=[];vv=[];rhs=[]
 def add(cols,vals,b):
  i=len(rhs);ii.extend([i]*len(cols));jj.extend(cols);vv.extend(vals);rhs.append(b)
 for j in range(k):
  for m in range(n):
   jv=np.array([-base[j,m,1],base[j,m,0]])/R
   for h,d in enumerate(dirs):
    val=float(r[j,m]@d);coeff=[-d[0],-d[1],-float(jv@d)]
    lo=off+m*nd+h;c=[3*j,3*j+1,3*j+2,lo]
    add(c+ [end],coeff+[-1,-1],-val)
    add(c,[-x for x in coeff]+[1],val)
 A=coo_matrix((vv,(ii,jj)),shape=(len(rhs),end+1)).tocsr()
 objective=np.zeros(end+1);objective[end]=1
 bounds=[(0,0) if j//3==3 else (-20,20) for j in range(off)]+[(None,None)]*(n*nd)+[(0,None)]
 ans=linprog(objective,A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
 if not ans.success:raise RuntimeError(ans.message)
 nonlin=ans.x[:off].reshape(k,3)
 tr2=tr+rotate(nonlin[:,:2],a);a2=a+nonlin[:,2]/R
 true=predict(test,t,l,dec)
 def metrics(tr,a):
  tt=np.stack([np.interp(t,knots,tr[:,i]) for i in (0,1)],axis=-1);aa=np.interp(t,knots,np.unwrap(a))
  coords=sensor_coordinates(true,tt,aa)
  _,u=support(coords-test)
  return dict(max_px=float(max(u)),p90_px=float(np.percentile(u,90)),radial_mm=float(max(np.linalg.norm(tt,axis=1))*35.6/6000),roll_deg=float(max(abs(np.degrees(aa)))))
 old=metrics(tr,a);new=metrics(tr2,a2);lo=pair_trail_lower(true[0],true[-1])
 if min(old['max_px'],new['max_px'])<lo-1e-5:raise AssertionError('violated pair lower')
 return dict(model=l['model'],focal=l['focal'],roi=roi,dec=dec,seconds=T,pair_lower_px=lo,old=old,new=new,selected='whole' if new['max_px']<=old['max_px'] else 'baseline',lp_sample_width=ans.fun)
def run(a):return evaluate(*a)
def main():
 l=[next(x for x in PROFILES if x['model']==m and x['focal']==f) for m,f in [('Lumix S 35/F1.8',35),('Lumix S 50/F1.4',50),('Lumix S 70-300/F4.5-5.6',70),('LUMIX S 100mm F2.8 MACRO',100),('LUMIX S 28-200/F4-7.1',200)]]
 args=[]
 for x in l:
  f=x['focal']
  for roi in (1,2/3):
   args.append((x,roi,41.26875,300))
   if f<=50 or f in (100,200):
    for dec in (0,45):
     T={0:{50:300,100:170,200:80},45:{50:300,100:280,200:140}}[dec][50 if f<=50 else f]
     args.append((x,roi,dec,T))
 with ProcessPoolExecutor(max_workers=4) as ex:rows=list(ex.map(run,args))
 for r in rows: print(r['model'],r['roi'],r['dec'],r['seconds'],round(r['old']['max_px'],3),round(r['new']['max_px'],3),round(r['pair_lower_px'],3),r['selected'])
 pathlib.Path('results/M2-44-whole-minimax.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
if __name__=='__main__':main()
