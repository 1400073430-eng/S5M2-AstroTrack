"""Conditional optical reference uncertainty bound for offline pose validation.
No hardware control. Certificates must come from independent measurements.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from .model import OMEGA,geometry
from .optimize import grid
from .pose_calibration import generate,calibrate,diversity,field_motion

PROFILES={'tight':(.01,.002),'moderate':(.03,.010),'loose':(.08,.050)}
LIMIT=.5

def reference_bound(focal,duration,pose_deg,time_s):
    if not all(math.isfinite(x) for x in (focal,duration,pose_deg,time_s)) or focal<=0 or duration<=0 or not 0<=pose_deg<=180 or time_s<0:
        raise ValueError('invalid independent bounds')
    p,roi,_=grid(focal,False,17);_,_,f=geometry(focal)
    rho=np.linalg.norm(p[roi],axis=1).max()/f
    theta=OMEGA*duration
    # Geodesic angle between C_ref and true C bounds Earth-axis difference.
    d_axis=2*np.sin(np.radians(pose_deg)/2)
    # Rodrigues difference, triangle inequality; outer product bound 2*d_axis.
    d_rot=(abs(np.sin(theta))+2*abs(1-np.cos(theta)))*d_axis
    # Additional duration mismatch: operator norm <= Omega * |dt|.
    d_ray=d_rot+OMEGA*time_s
    alpha=np.arctan(rho)+OMEGA*(duration+time_s)
    if alpha>=np.pi/2:return math.inf
    # Unit rays have z>=cos(alpha). For two forward unit rays, projection
    # difference <= f*||delta ray||/z_min^2 by Cauchy-Schwarz.
    return float(f*d_ray/np.cos(alpha)**2)

def adjudicate(observed,bound,eligible=True):
    if not eligible:return 'unavailable',None,None
    if bound is None or not math.isfinite(bound):return 'uncertain',None,None
    lo=max(0.,observed-bound);hi=observed+bound
    return ('pass' if hi<=LIMIT else 'fail' if lo>LIMIT else 'uncertain'),lo,hi

def run_case(case,seed,focal,profile):
    truth,p,ref,_=generate(case,12,seed)
    m,keep=calibrate(p[:12],ref[:12],True)
    eligible=m is not None and diversity(ref[:12],keep)
    e,tb=PROFILES[profile]
    q=reference_bound(focal,60,e,tb)
    row=dict(case=case,seed=seed,focal_mm=focal,profile=profile,pose_bound_deg=e,time_bound_s=tb,reference_error_bound_px=q)
    if not eligible:return dict(row,observed_px=None,actual_px=None,actual_ref_error_px=None,lower_px=None,upper_px=None,naive='unavailable',gate='unavailable',unknown_certificate='unavailable',invalid_certificate='unavailable')
    rng=np.random.default_rng(seed+317);n=len(p)-12
    axis=rng.normal(size=(n,3));axis/=np.linalg.norm(axis,axis=1)[:,None]
    ang=np.radians(e)*rng.uniform(0,1,n)
    rr=truth[12:]@Rotation.from_rotvec(axis*ang[:,None]).as_matrix()
    times=60+rng.uniform(-tb,tb,n)
    pred=p[12:]@m
    pts,roi,_=grid(focal,False,17);pts=pts[roi]
    measured=[];actual=[];reference=[]
    for a,b,c,t in zip(pred,truth[12:],rr,times):
        u=field_motion(a,pts,focal,60)
        v=field_motion(b,pts,focal,60)
        w=field_motion(c,pts,focal,t)
        actual.append(np.linalg.norm(u-v,axis=1).max())
        measured.append(np.linalg.norm(u-w,axis=1).max())
        reference.append(np.linalg.norm(v-w,axis=1).max())
    obs=float(max(measured));act=float(max(actual));referr=float(max(reference))
    g,lo,hi=adjudicate(obs,q)
    return dict(row,observed_px=obs,actual_px=act,actual_ref_error_px=referr,
                lower_px=lo,upper_px=hi,naive='pass' if obs<=LIMIT else 'fail',gate=g,
                unknown_certificate=adjudicate(obs,None)[0],invalid_certificate=adjudicate(obs,q*.01)[0])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,default=Path('results/M2-02.json'))
    a=p.parse_args()
    rows=[run_case(*r) for r in itertools.product(('clean','train_outliers','holdout_shift','permanent_yaw','cluster'),range(30),(24,100,500),PROFILES)]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows),'case/focal/reference combinations')
if __name__=='__main__':main()
