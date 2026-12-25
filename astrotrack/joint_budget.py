"""Joint optical, timing and illustrative execution residual budget.
Offline image coordinates only. No camera control or hardware model.
"""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from .model import OMEGA,PIXEL_UM,basis,geometry
from .optimize import grid

PROFILES={
    'ideal': dict(dec_error=0.,focal_error=0.,roll_error=0.,delay=0.,clock_rate=0.,jitter=0.,drift=0.,osc=0.),
    'low': dict(dec_error=.2,focal_error=.002,roll_error=.2,delay=.02,clock_rate=.0002,jitter=.005,drift=.05,osc=.025),
    'medium': dict(dec_error=.5,focal_error=.005,roll_error=.5,delay=.30,clock_rate=.001,jitter=.04,drift=.15,osc=.075),
}
BUDGET=np.array([.5,.15,.35])
DIRECTIONS=16

def rotate(p,a):
    c,s=np.cos(a),np.sin(a)
    return np.stack((p[...,0]*c-p[...,1]*s,p[...,0]*s+p[...,1]*c),axis=-1)

def motion(p,t,dec,focal,portrait,roll=0.,pole_crossing=False):
    # Vectorized exact spin in the celestial frame, independent check below.
    if pole_crossing:
        # Continue the local pointing meridian through the pole rather than
        # clipping a hypothetical pointing tilt; axes remain continuous.
        d=np.radians(dec)
        x=np.array([0.,-1.,0.]);y=np.array([np.sin(d),0.,-np.cos(d)])
        z=np.array([np.cos(d),0.,np.sin(d)])
        if portrait:x,y=y,-x
        b=np.column_stack((x,y,z))
    else:b=basis(dec,portrait)
    _,_,f=geometry(focal,portrait)
    a=np.radians(roll)
    pp=rotate(p,-a)
    rays=np.column_stack((pp/f,np.ones(len(p))))@b.T
    beta=-OMEGA*np.asarray(t)[:,None]
    c,s=np.cos(beta),np.sin(beta)
    x,y,z=rays.T
    v=np.stack((c*x-s*y,s*x+c*y,np.broadcast_to(z,(len(t),len(p)))),axis=-1)@b
    return rotate(f*v[...,:2]/v[...,2,None],a)

def pose(p,q):
    # Symmetric center points mean zero at origin; formula for proper planar rotation.
    tr=q.mean(axis=1); centered=q-tr[:,None,:]
    a=np.arctan2((p[:,0]*centered[:,:,1]-p[:,1]*centered[:,:,0]).sum(axis=1),
                 (p[None,:,:]*centered).sum(axis=(1,2)))
    return tr,a

def image(p,tr,a):
    return rotate(p[None,:,:],a[:,None])+tr[:,None,:]

def support(hist):
    widths=[]
    for phi in np.arange(DIRECTIONS)*np.pi/DIRECTIONS:
        widths.append(np.ptp(hist[:,:,0]*np.cos(phi)+hist[:,:,1]*np.sin(phi),axis=0))
    lo=np.max(widths,axis=0)
    return lo,lo/np.cos(np.pi/(2*DIRECTIONS))

def evaluate(dec,focal,duration,portrait,profile,dt=.1,geometry_signs=None):
    v=dict(PROFILES[profile])
    if geometry_signs is not None:
        if len(geometry_signs)!=3 or any(s not in (-1,1) for s in geometry_signs):
            raise ValueError('three signs must be -1 or +1')
        for k,s in zip(('dec_error','focal_error','roll_error'),geometry_signs):v[k]*=s
    p,c,corner=grid(focal,portrait,17)
    pc=p[c];points=np.concatenate((pc,p[corner]))
    t=np.linspace(0,duration,round(duration/dt)+1)
    true=motion(points,t,dec,focal,portrait)
    pred_dec=dec+v['dec_error'] if geometry_signs is not None else np.clip(dec+v['dec_error'],-90,90)
    pred_focal=focal*(1+v['focal_error'])
    pred=motion(pc,t,pred_dec,pred_focal,portrait,v['roll_error'],pole_crossing=geometry_signs is not None)
    tr,a=pose(pc,pred)
    ideal=image(points,tr,a)
    td=np.clip(t-v['delay']+v['clock_rate']*t+v['jitter']*np.sin(2*np.pi*.7*t),0,duration)
    trd,ad=pose(pc,motion(pc,td,pred_dec,pred_focal,portrait,v['roll_error'],pole_crossing=geometry_signs is not None))
    timed=image(points,trd,ad)
    # Independent illustrative smooth execution error in image-plane units.
    radius=np.max(np.linalg.norm(pc,axis=1))
    er=t[:,None]/duration*v['drift']*np.array([1.,-.5,.75])
    er+=v['osc']*np.sin(2*np.pi*.7*t[:,None]+np.array([0.,.7,1.3]))*np.array([1.,.5,1.])
    actual=image(points,trd+er[:,:2],ad+er[:,2]/radius)
    comp=[true-ideal,ideal-timed,timed-actual]
    direct=true-actual
    # Exact pointwise decomposition (up to floating precision).
    closure=float(np.max(abs(direct-sum(comp))))
    n=len(pc)
    b=[support(h) for h in comp]
    joint_l,joint_u=support(direct)
    sums=np.sum([x[1] for x in b],axis=0)
    if np.any(joint_u>sums+1e-8):raise AssertionError('sample-bound triangle violated')
    maxes=np.array([max(x[1][:n]) for x in b])
    # Demand is the predicted timed image transform, not a device command.
    # Peak values are measured from neutral image geometry (not prebias).
    tr_mm=trd*PIXEL_UM/1000
    roll_deg=np.degrees(ad)
    demand=dict(demand_x_mm=float(np.max(abs(tr_mm[:,0]))),
                demand_y_mm=float(np.max(abs(tr_mm[:,1]))),
                demand_radial_mm=float(np.max(np.linalg.norm(tr_mm,axis=1))),
                demand_roll_deg=float(np.max(abs(roll_deg))),
                demand_x_span_mm=float(np.ptp(tr_mm[:,0])),
                demand_y_span_mm=float(np.ptp(tr_mm[:,1])),
                demand_roll_span_deg=float(np.ptp(roll_deg)),
                demand_peak_speed_mm_s=float(np.max(np.linalg.norm(np.diff(tr_mm,axis=0)/np.diff(t)[:,None],axis=1))),
                demand_peak_roll_speed_deg_s=float(np.max(abs(np.diff(roll_deg)/np.diff(t)))))
    return dict(dec=dec,focal=focal,duration_s=duration,portrait=portrait,profile=profile,dt_s=dt,**demand,
        model_max_px=float(maxes[0]),timing_max_px=float(maxes[1]),execution_max_px=float(maxes[2]),
        joint_center_max_lower_px=float(max(joint_l[:n])),joint_center_max_upper_px=float(max(joint_u[:n])),
        sum_center_max_upper_px=float(max(sums[:n])),
        joint_center_median_upper_px=float(np.median(joint_u[:n])),
        joint_center_p90_upper_px=float(np.percentile(joint_u[:n],90)),
        joint_corner_max_upper_px=float(max(joint_u[n:])),closure_px=closure,
        strict_sample_pass=bool(np.all(maxes<=BUDGET) and max(sums[:n])<=1),
        image_screen_pass=bool(np.median(joint_u[:n])<=1 and np.percentile(joint_u[:n],90)<=2))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path,default=Path('results/G1-SIM-01.json'))
    a=ap.parse_args()
    scen=list(itertools.product((-75,-45,0,45,75,90),(20,24),(15,30,60,120),(False,True),PROFILES))
    rows=[evaluate(*s) for s in scen]
    finer=[evaluate(d,24,60,p,k,dt=.05) for d,p,k in itertools.product((0,75,90),(False,True),PROFILES)]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(dict(profiles=PROFILES,main=rows,refine=finer),indent=2,allow_nan=False)+'\n')
    print(len(rows),'main,',len(finer),'half-step')

if __name__=='__main__':main()
