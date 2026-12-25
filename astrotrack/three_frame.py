"""M1-04: three-frame temporal consistency (offline synthetic only).
Fixed thresholds before evaluation; truth is held out from all gates.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .noisy import N,catalog,true_field,associate,fit,predict,evaluate_estimate
from .model import geometry

CONSISTENCY_P90=.5  # pixel discrepancy extrapolated to target exposure
ADJACENT_FIT_BUDGET=1.0
LONG_FIT_BUDGET=.5
AXIS_NORM_TOL=.03

def pair(a,b,dt,T,focal,portrait):
    ii,jj=associate(a,b,a,22.)
    if len(ii)<15:return {"reason":"insufficient_matches"}
    out,mask,reason=fit(a[ii],b[jj],dt,focal,portrait)
    if out is None:return {"reason":reason}
    u,med=out
    return {"reason":"ok","u":u,"budget":float(med*T/dt),
            "inliers":int(mask.sum()),"dt":float(dt)}

def gate(pairs,grid,T,focal,portrait,norm_check=False):
    if any(p["reason"]!="ok" for p in pairs):
        return None,{"reason":"pair_fit_failed"}
    # Adjacent short pairs are used as consistency checks, the longer
    # pair uses the original stricter forecast-fit threshold.
    a,b,c=pairs # 0-20,20-40,0-40
    if a["budget"]>ADJACENT_FIT_BUDGET or b["budget"]>ADJACENT_FIT_BUDGET or c["budget"]>LONG_FIT_BUDGET:
        return None,{"reason":"pair_fit_budget"}
    motions=[predict(grid,p["u"],T,focal,portrait) for p in pairs]
    discrepancy=max(float(np.percentile(np.linalg.norm(x-y,axis=1),90))
                    for x,y in itertools.combinations(motions,2))
    norm_error=max(abs(float(np.linalg.norm(p["u"]))-1) for p in pairs)
    details={"consistency_p90":discrepancy,"max_axis_norm_error":norm_error}
    if discrepancy>CONSISTENCY_P90:
        return None,{**details,"reason":"temporal_inconsistent"}
    if norm_check and norm_error>AXIS_NORM_TOL:
        return None,{**details,"reason":"sidereal_rate_inconsistent"}
    # Longer span, lower localization leverage. No interpolation by
    # actual source IDs and no truth-dependent selection.
    return c["u"],{**details,"reason":"ok"}

def run_case(dec,focal,T,portrait,seed,*,retry=False,persistent=False):
    # Exact M1-03 RNG schedule for seeds 0-9. Seeds 10-19 use same
    # profile categories but independent random streams.
    profile=seed%10
    code=seed+100*dec+10000*focal+1000000*T+100000000*int(portrait)
    rng=np.random.default_rng(code)
    w,h,f=geometry(focal,portrait)
    base=rng.uniform([-w*.46,-h*.46],[w*.46,h*.46],(N,2))
    flux=rng.uniform(1200,14500,N)
    drop={j for i,j in cKDTree(base).query_pairs(3.)}
    keep=[i for i in range(N) if i not in drop]
    base,flux=base[keep],flux[keep]
    actual_f=focal*(1+rng.normal(0,.003))
    k=float(rng.normal(0,.0015))
    # Advance exactly the same prior draw sequence as M1-03, but never use it.
    rng.normal(0,2.5 if profile<8 else 6.)
    rng.normal(0,1.5 if profile<8 else 5.)
    gx,gy=np.meshgrid(np.linspace(-w*.46,w*.46,18),np.linspace(-h*.46,h*.46,18))
    hold=np.column_stack((gx.ravel(),gy.ravel()))
    hs=true_field(hold,0,dec,actual_f,portrait,k)
    he=true_field(hold,T,dec,actual_f,portrait,k)
    first,_=catalog(true_field(base,0,dec,actual_f,portrait,k),flux,rng,w,h,profile,0)
    frames=[first];times=[0.]
    for dt in (20.,40.):
        wind=np.zeros(2)
        if profile in (7,9):wind=rng.normal(0,.55,2)
        if persistent: wind += dt*np.array([.015,-.012])
        second,_=catalog(true_field(base,dt,dec,actual_f,portrait,k)+wind,flux,rng,w,h,profile,dt)
        frames.append(second);times.append(dt+rng.normal(0,.06 if profile<8 else .18))
    a,b,c=frames;_,t1,t2=times
    pairs=[pair(a,b,t1,T,focal,portrait),pair(b,c,t2-t1,T,focal,portrait),pair(a,c,t2,T,focal,portrait)]
    # M1-03 pure pre-shot baseline.
    baseline={"accepted":False,"reason":"extrapolation_budget"}
    for p,dt in ((pairs[0],20),(pairs[2],40)):
        baseline={"accepted":False,"reason":p["reason"] if p["reason"]!="ok" else "extrapolation_budget","pre_seconds":dt}
        if p["reason"]=="ok" and p["budget"]<=.5:
            baseline={"accepted":True,"reason":"ok","pre_seconds":dt}
            baseline.update(evaluate_estimate(p["u"],T,focal,portrait,hold,hs,he,w,h));break
    # Consistency evaluated on a nominal public grid, not held-out truth.
    xx,yy=np.meshgrid(np.linspace(-w/4,w/4,9),np.linspace(-h/4,h/4,9))
    grid=np.column_stack((xx.ravel(),yy.ravel()))
    out={"two_frame":baseline}
    for name,norm in (("three_frame",False),("three_plus_rate",True)):
        u,m=gate(pairs,grid,T,focal,portrait,norm)
        m["accepted"]=u is not None
        m["pre_seconds"]=40
        if u is not None:m.update(evaluate_estimate(u,T,focal,portrait,hold,hs,he,w,h))
        out[name]=m
    if retry:
        # One bounded extra shot, only if at least one candidate gate rejects.
        # Fixed latest triplet (20,40,60); never cherry-pick using truth.
        retry_pairs=None
        if not out["three_frame"]["accepted"] or not out["three_plus_rate"]["accepted"]:
            dt=60.
            wind=np.zeros(2)
            if profile in (7,9):wind=rng.normal(0,.55,2)
            if persistent: wind += dt*np.array([.015,-.012])
            fourth,_=catalog(true_field(base,dt,dec,actual_f,portrait,k)+wind,flux,rng,w,h,profile,dt)
            t3=dt+rng.normal(0,.06 if profile<8 else .18)
            retry_pairs=[pairs[1],pair(c,fourth,t3-t2,T,focal,portrait),
                         pair(b,fourth,t3-t1,T,focal,portrait)]
        for source,target,norm in (("three_frame","retry_three",False),
                                  ("three_plus_rate","retry_plus_rate",True)):
            if out[source]["accepted"]:
                out[target]={**out[source],"retried":False}
            else:
                u,m=gate(retry_pairs,grid,T,focal,portrait,norm)
                m["accepted"]=u is not None
                m["pre_seconds"]=60
                m["retried"]=True
                if u is not None:m.update(evaluate_estimate(u,T,focal,portrait,hold,hs,he,w,h))
                out[target]=m
    return {"dec":dec,"focal":focal,"duration":T,"portrait":portrait,"seed":seed,
            "rng_seed":code,"wind":profile in (7,9),"results":out}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/M1-04.json"))
    ap.add_argument("--quick",action="store_true")
    a=ap.parse_args()
    cases=list(itertools.product((0,45,75),(20,24),(60,120),(False,True),range(20)))
    if a.quick:cases=cases[:2]
    result=[run_case(*v) for v in cases]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(f"{len(result)} cases, {3*len(result)} route outcomes")
if __name__=="__main__":main()
