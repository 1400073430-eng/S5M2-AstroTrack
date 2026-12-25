"""Conditional continuous trajectory certification for synthetic optical markers.
No device I/O. Externally validated speed and measurement bounds are required.
"""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import pdist
from .nonideal import diameter_bounds

LIMIT=.35
MARKERS=np.array([[0.,0.],[-1.,-1.],[-1.,1.],[1.,-1.],[1.,1.]])
KINDS={'static':0.,'safe_ramp':.20,'near_ramp':.34,'over_ramp':.45,
       'safe_loop':.24,'hidden_pulse':.45,'mixed':.45}

def make_path(kind,duration):
    """Piecewise-linear synthetic paths. Exact diameter occurs at vertices."""
    if kind=='hidden_pulse':
        t=np.array([0.,duration/2-.02,duration/2,duration/2+.02,duration])
        p=np.array([0.,0.,1.,0.,0.])
        pose=np.column_stack((p,.2*p,.3*p))
    elif kind in ('safe_loop','mixed'):
        t=np.linspace(0,duration,33)
        a=2*np.pi*t/duration
        pose=np.column_stack((np.sin(a),.3*(1-np.cos(a)),.6*np.sin(2*a)))
        if kind=='mixed':pose[:,0]+=.8*t/duration
    else:
        t=np.array([0.,duration])
        pose=np.array([[0.,0.,0.],[1.,.2,.45]])
    # Translation + small angle edge displacement (+ cross-field variations).
    j=np.column_stack((-MARKERS[:,1],MARKERS[:,0]))/np.sqrt(2)
    xy=pose[:,None,:2]+pose[:,None,2,None]*j[None,:,:]
    d=max(pdist(xy[:,i]).max() for i in range(len(MARKERS)))
    xy*=KINDS[kind]/d if d else 0.
    v=np.linalg.norm(np.diff(xy,axis=0)/np.diff(t)[:,None,None],axis=2).max(axis=0)
    return t,xy,v

def bound_marker(t,y,duration,position_error=None,timing_error=0.,speed_bound=None):
    """Bound the diameter of a continuous Lipschitz path over [0,duration].
    Samples are instantaneous, in exposure. Timing error bounds actual against
    nominal sample time. Position error is Euclidean and uniformly bounded,
    not an RMS or a percentile.
    """
    t=np.asarray(t,float); y=np.asarray(y,float)
    if duration<=0 or not np.isfinite(duration) or not np.isfinite(timing_error) or timing_error<0:
        raise ValueError('invalid duration/timing bound')
    for a in (position_error,speed_bound):
        if a is not None and (not np.isfinite(a) or a<0):raise ValueError('invalid certificate')
    if y.shape!=(len(t),2) or not np.isfinite(t).all() or not np.isfinite(y).all() or np.any(np.diff(t)<=0) or np.any(t<0) or np.any(t>duration):
        raise ValueError('invalid samples')
    if not len(t):return 0.,None,duration,None
    # Max distance to nearest nominal sample, including both exposure edges.
    radius=max(float(t[0]),float(duration-t[-1]),float(np.max(np.diff(t))/2) if len(t)>1 else 0.)+timing_error
    l,u=diameter_bounds(y)
    if position_error is None:return 0.,None,radius,u
    lower=max(0.,l-2*position_error)
    upper=None if speed_bound is None else u+2*position_error+2*speed_bound*radius
    return lower,upper,radius,u

def judge(bounds):
    lower=max(v[0] for v in bounds)
    upper=None if any(v[1] is None for v in bounds) else max(v[1] for v in bounds)
    verdict='fail' if lower>LIMIT else 'pass' if upper is not None and upper<=LIMIT else 'uncertain'
    return lower,upper,verdict

def simulate(kind,duration,hz,gaps,seed):
    knots,path,speed=make_path(kind,duration)
    true_d=max(pdist(path[:,i]).max() for i in range(len(MARKERS)))
    t=np.arange(round(duration*hz)+1)/hz
    rng=np.random.default_rng(seed)
    actual=np.clip(t+rng.uniform(-.001,.001,len(t)),0,duration)
    keep=np.ones(len(t),bool)
    if gaps=='window':
        keep&=np.abs(t-duration/2)>.15
    if gaps=='edges':
        keep&=(t>=.20)&(t<=duration-.20)
    # Individual marker dropout: same exposure but separate time coverage.
    bounds=[];uncert=[];bad_cert=[];sample=[];endpoint=[]
    for i in range(len(MARKERS)):
        valid=keep&(rng.random(len(t))>=.03)
        tn=t[valid];ta=actual[valid]
        xy=np.column_stack([np.interp(ta,knots,path[:,i,k]) for k in range(2)])
        angle=rng.uniform(0,2*np.pi,len(ta));r=.02*np.sqrt(rng.random(len(ta)))
        xy+=r[:,None]*np.column_stack((np.cos(angle),np.sin(angle)))
        b=bound_marker(tn,xy,duration,.02,.001,speed[i]*1.05)
        bounds.append(b)
        # Hold observed geometry fixed, remove independent speed evidence.
        uncert.append((b[0],None,b[2],b[3]))
        # Invalid certificate counterexample: artificially underestimate by 100x.
        bad_cert.append(bound_marker(tn,xy,duration,.02,.001,speed[i]*.01))
        sample.append(b[3]);endpoint.append(float(np.linalg.norm(xy[-1]-xy[0])))
    lo,hi,verdict=judge(bounds)
    return dict(kind=kind,duration_s=duration,hz=hz,gaps=gaps,seed=seed,true_diameter_px=true_d,
                max_speed_px_s=float(speed.max()),cover_radius_s=max(b[2] for b in bounds),
                lower_px=lo,upper_px=hi,verdict=verdict,unverified_speed=judge(uncert)[2],
                deliberately_invalid_speed=judge(bad_cert)[2],sample_verdict='pass' if max(sample)<=LIMIT else 'fail',
                endpoint_verdict='pass' if max(endpoint)<=LIMIT else 'fail')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path,default=Path('results/IBIS-SIM-04.json'))
    a=ap.parse_args()
    rows=[simulate(*v) for v in itertools.product(KINDS,(60,120),(5,20,100),('normal','window','edges'),range(2))]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows),'cases')
if __name__=='__main__':main()
