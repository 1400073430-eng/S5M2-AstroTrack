"""Offline illustrative image-domain error budget; no device IO or hardware parameters."""
import argparse, itertools, json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull, QhullError
from .model import OMEGA, geometry, project_motion, fit_rigid
from .optimize import grid
from .actuator_demand import response

BUDGET=.35
RADIUS=np.hypot(1500,1000)
# Every magnitude is a hypothetical image-plane quantity, not a camera specification.
CASES={
    'baseline':{},
    'quant_0.05':{'quant':.05}, 'quant_0.1':{'quant':.1}, 'quant_0.25':{'quant':.25},
    'dead_0.05':{'dead':.05}, 'dead_0.15':{'dead':.15}, 'dead_0.3':{'dead':.3},
    'drift_0.05':{'drift':.05}, 'drift_0.15':{'drift':.15}, 'drift_0.3':{'drift':.3},
    'cross_0.002':{'cross':.002}, 'cross_0.005':{'cross':.005}, 'cross_0.01':{'cross':.01},
    'jitter_5ms':{'jitter':.005}, 'jitter_20ms':{'jitter':.020},
    'static_offset':{'static':.5},
    'combined_low':{'quant':.05,'dead':.05,'drift':.05,'cross':.002,'jitter':.005},
    'combined_mid':{'quant':.1,'dead':.15,'drift':.15,'cross':.005,'jitter':.020},
    'combined_high':{'quant':.25,'dead':.3,'drift':.3,'cross':.01,'jitter':.020},
}

def diameter_bounds(path, directions=32):
    """Bounds on sampled 2D trajectory diameter using directional projections."""
    p=np.asarray(path,float)
    if len(p)==0 or p.ndim!=2 or p.shape[1]!=2: raise ValueError('Nx2 path required')
    p=p-p[0]
    if np.max(np.abs(p))<1e-12: return (0.,0.)
    # Convex hull preserves extrema; rank-deficient paths can use raw samples.
    try: p=p[ConvexHull(p).vertices]
    except QhullError: pass
    phi=np.arange(directions)*np.pi/directions
    widths=np.ptp(p@np.stack([np.cos(phi),np.sin(phi)]),axis=0)
    lower=float(widths.max())
    return lower,lower/np.cos(np.pi/(2*directions))

def pose_at(t, dec, focal, portrait):
    # 1 s center-ROI rigid fit knots; roll expressed as edge displacement.
    p,roi,_=grid(focal,portrait,17)
    knots=np.arange(0,np.ceil(t[-1])+2)
    rows=[]
    for s in knots:
        tr,a,_=fit_rigid(p[roi],project_motion(p,s,dec,focal,portrait)[roi])
        rows.append([*tr,a*RADIUS])
    rows=np.asarray(rows)
    return np.column_stack([np.interp(t,knots,rows[:,i]) for i in range(3)])

def rendered_pose(p,z):
    a=z[:,2]/RADIUS
    c,s=np.cos(a),np.sin(a)
    x,y=p
    return np.column_stack([c*x-s*y+z[:,0],s*x+c*y+z[:,1]])

def simulate(dec,duration,portrait,name,dt=.001,seed=0):
    if name not in CASES: raise ValueError(name)
    v=CASES[name]
    t=np.linspace(0,duration,round(duration/dt)+1)
    target=pose_at(t,dec,24,portrait)
    phase=np.random.default_rng(seed).uniform(0,2*np.pi)
    # Delay and bounded correlated jitter, not a claim about real timing.
    td=np.clip(t-.05+v.get('jitter',0)*np.sin(2*np.pi*1.7*t+phase),0,duration)
    u=np.column_stack([np.interp(td,t,target[:,i]) for i in range(3)])
    dead=v.get('dead',0)
    u=np.sign(u)*np.maximum(np.abs(u)-dead,0)
    q=v.get('quant',0)
    if q: u=q*np.round(u/q)
    result=np.column_stack([response(u[:,i],dt,.1) for i in range(3)])
    # Coupling is a generic linear mixing of image-domain components.
    mix=np.array([[0.,1.,-1.],[-1.,0.,1.],[1.,-1.,0.]])
    result+=v.get('cross',0)*(result@mix.T)
    result+=t[:,None]/duration*v.get('drift',0)*np.array([1.,-.5,.75])
    # Static offset exists from before exposure; it need not produce a trail.
    result+=v.get('static',0)*np.array([1.,-.5,0.])
    w,h,_=geometry(24,portrait)
    pts=[(0,0),(-w/4,-h/4),(-w/4,h/4),(w/4,-h/4),(w/4,h/4)]
    bounds=[diameter_bounds(rendered_pose(p,target)-rendered_pose(p,result)) for p in pts]
    lo,hi=np.max(bounds,axis=0)
    return dict(dec=dec,duration_s=duration,portrait=portrait,case=name,seed=seed,dt_s=dt,
                center_lower_px=bounds[0][0],center_upper_px=bounds[0][1],
                roi_lower_px=float(lo),roi_upper_px=float(hi),
                endpoint_norm_px=float(np.linalg.norm(target[-1,:2]-result[-1,:2])),
                verdict='pass' if hi<=BUDGET else 'fail' if lo>BUDGET else 'uncertain')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path,default=Path('results/IBIS-SIM-02.json'))
    a=ap.parse_args()
    scenarios=list(itertools.product((0,45,75),(60,120),(False,True)))
    rows=[simulate(*s,k,dt=.002) for s in scenarios for k in CASES]
    fine=[simulate(*s,k,dt=.001) for s in scenarios for k in ('baseline','combined_mid')]
    repeated=[simulate(45,60,False,k,dt=.002,seed=i) for k in ('jitter_20ms','combined_mid') for i in range(1,6)]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(dict(cases=CASES,main=rows,half_step=fine,repeated=repeated),indent=2,allow_nan=False)+'\n')
    print(f'{len(rows)} main, {len(fine)} half step, {len(repeated)} jitter seeds')
if __name__=='__main__':main()
