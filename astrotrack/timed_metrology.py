"""E03-04 time-tagged point metrology simulation; not a camera driver.
A short strobe is modeled as finite integration; estimates use synthetic
centroid-error empirical draws, independent of the motion truth.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull,distance
from .noisy import psf_measure

T=60.
WIDTH=.002
JITTER=.001
MARKERS=20
MIN_MARKERS=15
PATHS=("zero","linear1","linear15","step","overshoot","pulse25ms","oscillation")
RATES=(1,5,20,100,200)

def path(t,kind,center):
    t=np.asarray(t,float)
    if kind=="zero": x=np.zeros_like(t);y=x.copy()
    elif kind=="linear1":x=t/T;y=0*t
    elif kind=="linear15":x=1.5*t/T;y=0*t
    elif kind=="step":x=np.clip((t-20)/.1,0,1)*.7+np.clip((t-40)/.1,0,1)*.8;y=0*t
    elif kind=="overshoot":
        x=t/T+1.4*np.maximum(0,1-abs(t-center)/.3);y=.2*np.sin(np.pi*t/T)
    elif kind=="pulse25ms":
        x=1.5*np.maximum(0,1-abs(t-center)/.0125);y=0*t
    elif kind=="oscillation":
        x=.75*np.sin(2*np.pi*3*t);y=.15*np.cos(2*np.pi*3*t)
    else:raise ValueError(kind)
    return np.stack((x,y),axis=-1)

def diameter(p):
    p=np.asarray(p,float)
    if len(p)<2:return 0.
    if np.linalg.matrix_rank(p-p[0],tol=1e-10)<2:
        v=p[np.argmax(np.linalg.norm(p-p[0],axis=1))]-p[0]
        n=np.linalg.norm(v)
        if n<1e-12:return 0.
        q=p@v/n
        return float(q.max()-q.min())
    h=ConvexHull(p).vertices
    return float(distance.pdist(p[h]).max())

def noise_library():
    rng=np.random.default_rng(2405)
    errors=[]
    for i in range(1600):
        p=rng.uniform(-.5,.5,2)
        q=psf_measure(p,3000 if i%2==0 else 9500,rng,gradient=2.)
        if q is not None:errors.append(q-p)
    a=np.array(errors);return a-np.median(a,axis=0)

def run_one(kind,rate,seed,noise):
    # Same motion for all sample rates in each scenario/seed.
    truth_rng=np.random.default_rng(2000+seed)
    center=float(truth_rng.uniform(20.,40.))
    # Exact waveform extrema included in addition to a 1 ms truth grid.
    extra=[center,center-.0125,center+.0125,center-.3,center+.3,20,20.1,40,40.1]
    tt=np.unique(np.r_[np.arange(0,T+.0001,.001),extra])
    truth=path(tt,kind,center);dtrue=diameter(truth)
    rng=np.random.default_rng(seed+1000*rate+1000000*PATHS.index(kind))
    t=np.linspace(0,T,int(T*rate)+1)
    actual=np.clip(t+rng.uniform(-JITTER,JITTER,len(t)),0,T)
    # Finite exposure gate, five midpoint samples.
    q=np.mean([path(np.clip(actual+WIDTH*u,0,T),kind,center)
                  for u in (np.arange(5)+.5)/5-.5],axis=0)
    noisy=q[:,None,:]+noise[rng.integers(0,len(noise),(len(t),MARKERS))]
    # Random lost marker detections and frames, plus a deliberately missing
    # 150ms interval centered on the event in a stress seed.
    seen=rng.random((len(t),MARKERS))>=.025
    frames=(rng.random(len(t))>=.004)
    if seed==5:frames &= abs(t-center)>.075
    frames[[0,-1]]=True
    ok=frames&(seen.sum(axis=1)>=MIN_MARKERS)
    idx=np.flatnonzero(ok)
    obs=np.array([np.median(noisy[i,seen[i]],axis=0) for i in idx])
    if len(idx)<2:
        return {"path":kind,"rate_hz":rate,"seed":seed,"valid":False}
    d=diameter(obs); ds=diameter(q[idx])
    maxgap=float(np.diff(t[idx]).max())
    if idx[0]!=0:maxgap=max(maxgap,float(2*t[idx[0]]))
    if idx[-1]!=len(t)-1:maxgap=max(maxgap,float(2*(T-t[idx[-1]])))
    e=np.linalg.norm(obs-q[idx],axis=1)
    # Conditional noiseless sampling bound if a speed limit is independently
    # known. A simulated speed limit is not evidence of real motion bandwidth.
    v={"zero":0.,"linear1":1/T,"linear15":1.5/T,"step":8.,
       "overshoot":1/T+1.4/.3+.2*np.pi/T,"pulse25ms":120.,
       "oscillation":2*np.pi*3*np.hypot(.75,.15)}[kind]
    conditional=v*(maxgap+2*JITTER+WIDTH)
    return {"path":kind,"rate_hz":rate,"seed":seed,"valid":True,
            "truth_diameter_px":dtrue,"truth_end_delta_px":float(np.linalg.norm(truth[-1]-truth[0])),
            "sample_diameter_px":ds,"measured_diameter_px":d,
            "miss_1p25":bool(dtrue>1.25 and d<=1.25),
            "false_above_1p25":bool(dtrue<=1.25 and d>1.25),
            "sample_underestimate_px":max(0.,dtrue-ds),"measured_error_px":d-dtrue,
            "max_gap_s":maxgap,"missing_frames":int(len(t)-len(idx)),
            "sample_count":int(len(idx)),"centroid_max_error_px":float(e.max()),
            "conditional_sample_bound_px":conditional,
            "conditional_bound_holds":bool(dtrue<=ds+conditional+1e-6),
            "gap_flag":bool(maxgap>1.5/rate)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/E03-04.json"))
    ap.add_argument("--quick",action="store_true")
    a=ap.parse_args()
    noise=noise_library()
    cases=list(itertools.product(PATHS,RATES,range(6)))
    if a.quick:cases=cases[:5]
    rows=[run_one(*c,noise) for c in cases]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps({"noise_samples":len(noise),"noise_p90_px":float(np.percentile(np.linalg.norm(noise,axis=1),90)),"cases":rows},indent=2,allow_nan=False)+"\n")
    print(f"{len(rows)} time-tagged cases")
if __name__=="__main__":main()
