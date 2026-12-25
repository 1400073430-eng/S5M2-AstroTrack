"""Synthetic offline frame registration; no intra-exposure deblurring or device I/O."""
import pathlib,sys,json,itertools
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scripts.run_projection_ablation import project,MODELS
from astrotrack.rigid_limit import roi_grid

def design(z,degree):
 x,y=z.T
 return np.column_stack([x**i*y**j for i in range(degree+1) for j in range(degree+1-i)])
def reg(src,dst,test,model):
 # Normalize coordinates for numerical conditioning.
 s,d,v=src/3000,dst/3000,test/3000
 if model=='similarity':
  x,y=s.T; z=np.zeros(len(s)); one=np.ones(len(s))
  A=np.vstack([np.column_stack([x,-y,one,z]),np.column_stack([y,x,z,one])])
  a,b,c,e=np.linalg.lstsq(A,np.r_[d[:,0],d[:,1]],rcond=None)[0]
  u,w=v.T; return 3000*np.column_stack([a*u-b*w+c,b*u+a*w+e])
 if model=='homography':
  x,y=s.T; u,vv=d.T; z=np.zeros(len(s)); one=np.ones(len(s))
  A=np.vstack([np.column_stack([x,y,one,z,z,z,-u*x,-u*y]),np.column_stack([z,z,z,x,y,one,-vv*x,-vv*y])])
  h=np.linalg.lstsq(A,np.r_[u,vv],rcond=None)[0]
  den=1+v@h[6:]
  return 3000*np.column_stack([(v@h[:2]+h[2])/den,(v@h[3:5]+h[5])/den])
 degree=1 if model=='affine' else 3
 return 3000*design(v,degree)@np.linalg.lstsq(design(s,degree),d,rcond=None)[0]
def main():
 rng=np.random.default_rng(37)
 rows=[]
 for proj,t,noise in itertools.product(MODELS,[-150,150],[0,.05,.2]):
  # Uniform fit stars with edge anchor points; withheld validation points.
  p=np.column_stack([rng.uniform(-3000,3000,100),rng.uniform(-2000,2000,100)])
  q=project(p,[t],41.26875,50,proj)[0]
  ptest=roi_grid(50,1,19);qtest=project(ptest,[t],41.26875,50,proj)[0]
  src=q+rng.normal(0,noise,q.shape);dst=p+rng.normal(0,noise,p.shape)
  for method in ['similarity','affine','homography','cubic']:
   pred=reg(src,dst,qtest,method)
   err=np.linalg.norm(pred-ptest,axis=1)
   rows.append(dict(projection=proj,t_s=t,noise_px=noise,method=method,p95=float(np.percentile(err,95)),max=float(max(err)),rmse=float(np.sqrt(np.mean(err**2)))))
 for n in (0,.05,.2):
  for m in ('similarity','affine','homography','cubic'):
   r=[x for x in rows if x['noise_px']==n and x['method']==m]
   print(n,m,max(x['p95'] for x in r),max(x['max'] for x in r),sum(x['p95']<=.35 for x in r),'/',len(r))
 pathlib.Path('results/M2-38-registration.json').write_text(json.dumps(dict(scope='synthetic independent points, not within-frame smear restoration',rows=rows),indent=2)+'\n')
def repeat():
 rows=[]
 for seed,proj,t in itertools.product(range(10),MODELS,[-150,150]):
  rng=np.random.default_rng(seed)
  p=np.column_stack([rng.uniform(-3000,3000,100),rng.uniform(-2000,2000,100)])
  q=project(p,[t],41.26875,50,proj)[0]
  pt=roi_grid(50,1,19); qt=project(pt,[t],41.26875,50,proj)[0]
  src=q+rng.normal(0,.05,q.shape); dst=p+rng.normal(0,.05,p.shape)
  e=np.linalg.norm(reg(src,dst,qt,'cubic')-pt,axis=1)
  rows.append([seed,proj,t,float(np.percentile(e,95)),float(max(e))])
 print('repeat',len(rows),max(r[3] for r in rows),max(r[4] for r in rows),sum(r[3]<=.35 for r in rows))
 pathlib.Path('results/M2-38-repeat.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
if __name__=='__main__':
 main()
 repeat()
