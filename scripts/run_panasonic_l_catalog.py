"""Catalog sweep using Lensfun reference coefficients. Only ideal image-plane geometry."""
import itertools,json,pathlib,sys,math
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from astrotrack.model import PIXEL_UM
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from astrotrack.joint_budget import support
from scripts.run_star_feedback import field
from scripts.run_lensfun_reference import forward,inverse
DB=json.loads((pathlib.Path(__file__).resolve().parents[1]/'evidence/lensfun-panasonic-l-profiles.json').read_text(encoding='utf-8'))
PROFILES=[]
for m in DB['models']:
 for d in m['dist']:
  abc=[float(d.get(k,0)) for k in ('a','b','c')] if d['model']=='ptlens' else [0.,float(d['k1']),0.]
  PROFILES.append(dict(model=m['model'],focal=float(d['focal']),distortion=d['model'],abc=abc))
DURATIONS=[5,10,20,30,60,120,180,240,300]
def predict(p,t,l,dec):
 fl=l['focal'];abc=l['abc']
 q=inverse(np.asarray(p),abc)
 return forward(field(q,t,[dec,0.,math.log(fl/50),0]),abc)
def eval_one(l,roi,dec,dur,refine=False):
 ntrain=9 if refine else 7;ncheck=18 if refine else 13
 train=roi_grid(l['focal'],roi,ntrain);test=roi_grid(l['focal'],roi,ncheck)
 if np.max(abs(forward(inverse(test,l['abc']),l['abc'])-test))>1e-7:raise AssertionError('roundtrip')
 t=np.linspace(-dur/2,dur/2,2*math.ceil(dur/2)+1 if refine else 61)
 q=predict(train,t[[0,len(t)//2,-1]],l,dec);fits=[minimax(train,v) for v in q]
 tr=np.stack([np.interp(t,t[[0,len(t)//2,-1]],[z[0][i] for z in fits]) for i in (0,1)],axis=-1)
 a=np.interp(t,t[[0,len(t)//2,-1]],np.unwrap([z[1] for z in fits]))
 actual=predict(test,t,l,dec);_,u=support(sensor_coordinates(actual,tr,a)-test)
 lo=pair_trail_lower(actual[0],actual[-1])
 if float(max(u))+1e-5<lo:raise AssertionError('lower bound')
 return dict(pair_lower_px=float(lo),geom_max_px=float(max(u)),geom_p90_px=float(np.percentile(u,90)),radial_mm=float(max(np.linalg.norm(tr,axis=1))*PIXEL_UM/1000),roll_deg=float(max(abs(np.degrees(a)))))
def group(args):
 l,roi=args;rows=[]
 for dec,dur in [(41.26875,d) for d in DURATIONS]+[(0,300),(45,300),(90,300)]:
  try:
   v=eval_one(l,roi,dec,dur)
   refined=dur==300 or any(abs(v['geom_max_px']-b)<.18 for b in (.5,1.,2.))
   if refined:
    q=eval_one(l,roi,dec,dur,True);v={k:max(v[k],q[k]) for k in v}
   rows.append(dict(model=l['model'],focal=l['focal'],roi=roi,dec=dec,seconds=dur,**v,refined=refined,status='ideal_geometry_only'))
  except (ValueError,AssertionError) as e:
   rows.append(dict(model=l['model'],focal=l['focal'],roi=roi,dec=dec,seconds=dur,status='unsupported_model',reason=str(e)))
 return rows
def main():
 args=list(itertools.product(PROFILES,(1,2/3)));rows=[]
 with ProcessPoolExecutor(max_workers=4) as ex:
  for i,v in enumerate(ex.map(group,args)):
   rows.extend(v)
   if i%10==0:print('progress',i+1,'/',len(args),flush=True)
 summary=[]
 for l,roi in args:
  rr=[r for r in rows if r['model']==l['model'] and r['focal']==l['focal'] and r['roi']==roi and r['dec']==41.26875 and r['status']=='ideal_geometry_only']
  q=next((r for r in rr if r['seconds']==300),None)
  if q:
   summary.append(dict(model=l['model'],focal=l['focal'],roi=roi,**{f'longest_{th}px_s':max([r['seconds'] for r in rr if r['geom_max_px']<=th],default=None) for th in (.5,1,2)},max_300_px=q['geom_max_px'],p90_300_px=q['geom_p90_px'],lower_300_px=q['pair_lower_px'],radial_300_mm=q['radial_mm'],roll_300_deg=q['roll_deg']))
 out=dict(scope='ideal geometric screen, no hardware motion or thermal pass',count_profiles=len(PROFILES),rows=rows,summary=summary)
 pathlib.Path('results/M2-43-lens-catalog.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('done',len(rows),'valid',sum(r['status']=='ideal_geometry_only' for r in rows),'refined',sum(r.get('refined',False) for r in rows))
if __name__=='__main__':main()
