"""Offline optical projection sensitivity. No hardware control.
Hypothetical projections are not measured S5M2 lenses.
"""
import itertools,json,math,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.optimize import brentq
from astrotrack.model import basis,geometry,OMEGA,PIXEL_UM
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from astrotrack.joint_budget import support,motion

MODELS={
 'rectilinear':(np.tan,np.arctan),
 'equidistant':(lambda t:t,lambda r:r),
 'orthographic':(np.sin,np.arcsin),
 'equisolid':(lambda t:2*np.sin(t/2),lambda r:2*np.arcsin(r/2)),
 'stereographic':(lambda t:2*np.tan(t/2),lambda r:2*np.arctan(r/2)),
}
for k in (-.15,-.075,.075,.15):
 def fw(t,k=k):
  r=np.tan(t);return r*(1+k*r*r)
 def inv(r,k=k):
  return np.array([math.atan(brentq(lambda z:z*(1+k*z*z)-v,0,1.0)) for v in r])
 MODELS[f'brown_k1_{k:+.3f}']=(fw,inv)

def project(p,t,dec,fl,model):
 _,_,f=geometry(fl)
 fw,inv=MODELS[model]
 rad=np.linalg.norm(p,axis=1)
 unit=np.divide(p,rad[:,None],out=np.zeros_like(p),where=rad[:,None]>0)
 theta=inv(rad/f)
 local=np.column_stack((unit*np.sin(theta[:,None]),np.cos(theta)))
 b=basis(dec);rays=local@b.T
 beta=-OMEGA*np.asarray(t)[:,None];c,s=np.cos(beta),np.sin(beta)
 x,y,z=rays.T
 v=np.stack((c*x-s*y,s*x+c*y,np.broadcast_to(z,(len(t),len(p)))),axis=-1)@b
 r=np.linalg.norm(v[...,:2],axis=-1)
 th=np.arctan2(r,v[...,2])
 return f*fw(th)[...,None]*np.divide(v[...,:2],r[...,None],out=np.zeros_like(v[...,:2]),where=r[...,None]>0)

def eval_model(roi,model,dt=1,ntrain=9,ncheck=18):
 f=50;dec=41.26875;sec=300
 p=roi_grid(f,roi,ntrain); test=roi_grid(f,roi,ncheck)
 t=np.linspace(-150,150,int(300/dt)+1)
 q=project(p,t,dec,f,model);qc=project(test,t,dec,f,model)
 if np.max(abs(q[len(t)//2]-p))>1e-7:raise AssertionError('projection roundtrip')
 if model=='rectilinear' and np.max(abs(q-motion(p,t,dec,f,False)))>1e-7:raise AssertionError('pinhole regression')
 # Generic rigid planar fit at three knots. Evaluate independent dense grid.
 idx=[0,len(t)//2,len(t)-1];fits=[minimax(p,q[j]) for j in idx]
 tr=np.stack([np.interp(t,t[idx],[x[0][i] for x in fits]) for i in (0,1)],axis=-1)
 a=np.interp(t,t[idx],np.unwrap([x[1] for x in fits]))
 residual=sensor_coordinates(qc,tr,a)-test
 _,u=support(residual)
 lower=pair_trail_lower(qc[0],qc[-1])
 if np.max(u)+1e-6<lower:raise AssertionError('violated lower')
 # Conceptual unrestricted image-plane affine per instantaneous sample, NOT
 # achievable by a translating/rotating sensor or a single integrated exposure.
 X=np.column_stack((p,np.ones(len(p)))); Xt=np.column_stack((test,np.ones(len(test))))
 B=np.einsum('ij,tjk->tik',np.linalg.pinv(X),q)
 affine=qc-np.einsum('ij,tjk->tik',Xt,B)
 _,au=support(affine)
 return dict(model=model,roi=roi,dt=dt,ncheck=ncheck,pair_lower=float(lower),rigid_max=float(max(u)),rigid_p90=float(np.percentile(u,90)),affine_max=float(max(au)),radial_mm=float(max(np.linalg.norm(tr,axis=1))*PIXEL_UM/1000))
def main():
 rows=[eval_model(r,m) for r,m in itertools.product((1,.5,.25,.18),MODELS)]
 # Recheck all full frame with more dense grid, half step.
 ref=[eval_model(1,m,.5,11,24) for m in MODELS]
 for x in rows+ref: print(x,flush=True)
 pathlib.Path('results/M2-38-projection.json').write_text(json.dumps(dict(scope='hypothetical_projection_ideal_rigid',rows=rows,refined_full=ref),indent=2)+'\n')
if __name__=='__main__': main()
