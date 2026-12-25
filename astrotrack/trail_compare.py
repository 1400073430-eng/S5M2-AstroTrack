"""E03-02 multiple-reference PSF and competing path models (synthetic).
Uncertainty intervals are local approximations, not validated RAW confidence bounds.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.optimize import least_squares
from .trail import X,Y,GREEN,truth,observe,initial,model

MODELS=("zero","linear","step","dwell")

def point(x,y,cx,cy,s):
    return (ndtr((x+.5-cx)/s)-ndtr((x-.5-cx)/s))*(ndtr((y+.5-cy)/s)-ndtr((y-.5-cy)/s))

def kernel(x,y,cx,cy,s,kind,dx=0.,dy=0.):
    if kind=="zero":return point(x,y,cx,cy,s)
    if kind=="linear":return model(x,y,cx,cy,s,dx,dy)
    a=point(x,y,cx-dx/2,cy-dy/2,s)
    b=point(x,y,cx+dx/2,cy+dy/2,s)
    w=.5 if kind=="step" else .8
    return w*a+(1-w)*b

def prepare(obs,mode):
    y,n,ok,sat=obs
    ok=ok&(GREEN if mode=="green" else np.ones_like(GREEN))
    if sat or ok.sum()<30:return None
    cx,cy,amp,bg,d=initial(y,ok)
    start=[cx,cy,min(amp*(2 if mode=="green" else 1),40000),np.clip(bg,-90,290),0.,0.]
    return X[ok],Y[ok],y[ok],n[ok],start,d

def fit_ref(obs,mode):
    d=prepare(obs,mode)
    if d is None:return None
    x,y,z,n,start,_=d
    def resid(q):
        cx,cy,amp,b,gx,gy,s=q
        return (amp*point(x,y,cx,cy,s)+b+gx*x+gy*y-z)/n
    r=least_squares(resid,start+[.85],bounds=([-2,-2,0,-100,-20,-20,.35],[2,2,50000,300,20,20,1.8]),x_scale='jac',max_nfev=65)
    return float(r.x[6]) if r.success else None

def fit_path(obs,mode,kind,mu,sd):
    d=prepare(obs,mode)
    if d is None:return None
    x,y,z,n,start,direction=d
    low=[-2,-2,0,-100,-20,-20,.35]
    high=[2,2,50000,300,20,20,1.8]
    init=start+[mu]
    def resid(q):
        cx,cy,amp,b,gx,gy,s=q[:7]
        dx,dy=(0.,0.) if kind=="zero" else q[7:9]
        rr=(amp*kernel(x,y,cx,cy,s,kind,dx,dy)+b+gx*x+gy*y-z)/n
        return np.r_[rr,(s-mu)/sd]
    if kind=="zero":
        starts=[init]
    else:
        perp=np.array([-direction[1],direction[0]])
        v=.8 if kind=="linear" else .6
        starts=[init+list(direction*v),init+list(perp*v)]
        if kind=="dwell":starts += [init+list(-direction*v)]
        low += [-3,-3];high += [3,3]
    out=[least_squares(resid,q,bounds=(low,high),x_scale='jac',max_nfev=65) for q in starts]
    valid=[r for r in out if r.success]
    if not valid:return None
    r=min(valid,key=lambda r:r.cost)
    bic=float(2*r.cost+len(r.x)*np.log(len(z)+1))
    length=0. if kind=="zero" else float(np.linalg.norm(r.x[7:9]))
    interval=None
    if kind!="zero" and length>.2:
        try:
            # Full parameter covariance includes the reference-width penalty.
            # Approximation is deliberately not reported near singular zero-length fits.
            if np.linalg.matrix_rank(r.jac)==len(r.x):
                cov=np.linalg.pinv(r.jac.T@r.jac,hermitian=True)
                g=r.x[7:9]/length
                v=float(g@cov[7:9,7:9]@g)
                if v>=0 and np.isfinite(v):
                    se=math.sqrt(v)
                    interval=[max(0.,length-1.96*se),length+1.96*se]
        except np.linalg.LinAlgError:pass
    return {"bic":bic,"length":length,"interval":interval,"sigma":float(r.x[6])}

def classify(fits):
    best=min(fits,key=lambda k:fits[k]["bic"])
    b=fits[best]["bic"]
    plausible=[k for k in fits if fits[k]["bic"]-b<=6]
    nonuniform=min(fits["step"]["bic"],fits["dwell"]["bic"])+6<min(fits["linear"]["bic"],fits["zero"]["bic"])
    # For threshold classification, require all plausible nonzero models
    # to agree based on local intervals. Zero model is unresolved, not
    # evidence for an accurate zero-length measurement.
    decisive="uncertain"
    if "zero" not in plausible and all(fits[k]["interval"] is not None for k in plausible):
        lo=min(fits[k]["interval"][0] for k in plausible)
        hi=max(fits[k]["interval"][1] for k in plausible)
        if hi<1.25:decisive="below"
        elif lo>1.25:decisive="above"
    return {"best":best,"plausible":plausible,"length":fits[best]["length"],
            "decision":decisive,"nonuniform_confirmed":bool(nonuniform),
            "zero_preferred":bool(best=="zero"),"fits":fits}

def estimate(refs,long,mode):
    ss=[fit_ref(r,mode) for r in refs]
    ms=[s for s in ss if s is not None]
    if len(ms)<3:return {"valid":False,"reason":"reference_insufficient"}
    # Four independent phases, average width with uncertainty floor for
    # model mismatch; no truth access in the fitting code.
    mu=float(np.mean(ms)); sd=max(.01,float(np.std(ms,ddof=1)/math.sqrt(len(ms))))
    fits={k:fit_path(long,mode,k,mu,sd) for k in MODELS}
    if any(v is None for v in fits.values()):return {"valid":False,"reason":"candidate_fit"}
    return {"valid":True,"ref_mean":mu,"ref_se":sd,"ref_count":len(ms),**classify(fits)}

def run_case(length,angle_deg,sigma,flux,seed,shape):
    code=seed+100*round(length*10)+10000*angle_deg+1000000*round(sigma*100)+100000000*int(flux)+{"linear":0,"step":2_000_000_000_000,"dwell":4_000_000_000_000}[shape]
    rng=np.random.default_rng(code)
    phase=rng.uniform(-.5,.5,2);short_phase=rng.uniform(-.5,.5,2)
    hot=tuple(rng.integers(0,11,2))
    ref=observe(rng,truth(*short_phase,sigma,0,0,"linear"),8000,1.3,hot)
    long=observe(rng,truth(*phase,sigma,length,np.deg2rad(angle_deg),shape),flux,2.1,hot)
    # Long exposure bytes match E03-01; added references use new RNG draws.
    refs=[ref]
    for _ in range(3):
        ph=rng.uniform(-.5,.5,2)
        refs.append(observe(rng,truth(*ph,sigma,0.,0.,"linear"),8000,1.3,hot))
    return {"truth_length":length,"angle":angle_deg,"truth_sigma":sigma,"flux":flux,"seed":seed,
            "shape":shape,"rng_seed":code,"out":{m:estimate(refs,long,m) for m in ("all_neutral","green")}}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/E03-02.json"))
    ap.add_argument("--quick",action="store_true")
    a=ap.parse_args()
    cases=list(itertools.product((0.,.5,1.,1.5,2.),(0,30,60,90),(.65,1.),(3000,9500),range(4),("linear",)))
    nonlinear=list(itertools.product((1.,1.5,2.),(0,45),(.65,1.),(3000,9500),range(3),("step","dwell")))
    if a.quick:cases=cases[:3];nonlinear=nonlinear[:1]
    result=[run_case(*c) for c in cases+nonlinear]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(f"{len(result)} cases; {len(result)*2} measurement pipelines")
if __name__=="__main__":main()
