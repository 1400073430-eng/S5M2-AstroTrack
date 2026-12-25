"""M1-03: deterministic synthetic centroid/correspondence pilot.

The simulator renders individual PSF patches around known source locations;
it is not blind full-frame star detection. Truth IDs never enter the fit.
The evaluator uses a disjoint spherical-oracle field and raw point errors.
No camera interface or hardware assumption.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.optimize import least_squares
from .model import OMEGA,basis,geometry,spherical_oracle
from .optimize import weighted_fit,apply
N=96

def axis(dec,portrait):
    return -basis(dec,portrait).T @ np.array([0.,0.,1.])

def predict(p,unit,dt,focal,portrait):
    _,_,f=geometry(focal,portrait)
    ray=np.column_stack((p/f,np.ones(len(p))))
    v=Rotation.from_rotvec(unit*OMEGA*dt).apply(ray)
    return f*v[:,:2]/v[:,2,None]

def distort(p,k,f):
    return p*(1+k*np.sum((p/f)**2,axis=1)[:,None])

def true_field(p,t,dec,focal,portrait,k):
    _,_,f=geometry(focal,portrait)
    return distort(spherical_oracle(p,t,dec,focal,portrait),k,f)

def psf_measure(center,flux,rng,cloud=False,artifact=False,gradient=0.):
    """11x11 photon/read-noise stamp, plane background and hot-pixel rejection."""
    cx,cy=np.rint(center).astype(int)
    y,x=np.mgrid[-5:6,-5:6]
    dx,dy=center-np.array([cx,cy])
    if cloud:
        flux*=.45; dx+=rng.normal(0,.16);dy+=rng.normal(0,.16)
    ps=np.exp(-((x-dx)**2+(y-dy)**2)/(2*.95**2)); ps*=flux/ps.sum()
    bg=70+gradient*x+0.5*gradient*y
    z=rng.poisson(np.maximum(1,bg+ps)).astype(float)+rng.normal(0,3,ps.shape)
    if artifact:
        if rng.random()<.5:
            iy,ix=rng.integers(0,11,2);z[iy,ix]+=1800
        else:
            row=int(rng.integers(0,11));z[row,2:9]+=450
    if z.max()>3200: return None # conservative saturated/artifact cut
    border=(abs(x)>=4)|(abs(y)>=4)
    X=np.column_stack((np.ones(border.sum()),x[border],y[border]))
    v=z[border]; median=np.median(v); ok=abs(v-median)<max(35,5*np.median(abs(v-median)))
    if ok.sum()<10:return None
    co=np.linalg.lstsq(X[ok],v[ok],rcond=None)[0]
    z=z-co[0]-co[1]*x-co[2]*y
    core=(x*x+y*y)<=9
    z=np.where(core,np.maximum(z-15,0),0)
    total=z.sum()
    if total<400: return None
    # Reject isolated hot-pixel domination and extreme centroid offsets.
    if z.max()/total>.55:return None
    estimate=np.array([(z*x).sum(),(z*y).sum()])/total
    if np.linalg.norm(estimate)>1.6:return None
    return np.array([cx,cy])+estimate

def catalog(p,flux,rng,w,h,seed,t):
    q=[]; ident=[]
    for i,xy in enumerate(p):
        if rng.random()<(.10 if seed<5 else .26): continue
        cloud=seed>=4 and rng.random()<.35
        a=psf_measure(xy,flux[i],rng,cloud=cloud,artifact=rng.random()<.12,
                      gradient=1.5+2.*(xy[0]/w))
        if a is not None:q.append(a);ident.append(i)
    # False detections including isolated hot pixels/short trails. Independent
    # false coordinates plus persistent fixed-pixel artifacts in both frames.
    for i in range(6):
        q.append(rng.uniform([-w/2,-h/2],[w/2,h/2]));ident.append(-1)
    fixed=np.random.default_rng(999+seed).uniform([-w/2,-h/2],[w/2,h/2],(4,2))
    q.extend(fixed);ident.extend([-2]*len(fixed))
    perm=rng.permutation(len(q))
    return np.asarray(q)[perm],np.asarray(ident)[perm]

def associate(a,b,pred,radius):
    dist,j=cKDTree(b).query(pred)
    _,i=cKDTree(pred).query(b)
    k=np.arange(len(a))
    ok=(dist<=radius)&(i[j]==k)
    return k[ok],j[ok]

def fit(a,b,dt,focal,portrait,prior=None,pred0=None):
    """Robust rotation fit, independent of source IDs. dt is measured."""
    initial=np.zeros(3) if prior is None else prior.copy()
    def resid(u,p,q): return (predict(p,u,dt,focal,portrait)-q).ravel()
    try:
        r=least_squares(lambda u:resid(u,a,b),initial,loss="soft_l1",f_scale=.18,
                        bounds=(-1.5,1.5),max_nfev=60)
        e=np.linalg.norm(resid(r.x,a,b).reshape(-1,2),axis=1)
        mask=e<=max(.18, min(.65,3*np.median(e)))
        if mask.sum()<15:return None,mask,"insufficient_inliers"
        p,q=a[mask],b[mask]
        quads=len(set((p[:,0]>=0).astype(int)+2*(p[:,1]>=0).astype(int)))
        if quads<3:return None,mask,"insufficient_coverage"
        def objective(u):
            z=resid(u,p,q)
            # Weak prior: per-coordinate error scale .12 px; prior angular
            # axis component std .08 for a few degrees, not device evidence.
            if prior is not None:z=np.r_[z,(u-prior)*(.12/.08)]
            return z
        r=least_squares(objective,r.x,loss="soft_l1",f_scale=.18,bounds=(-1.5,1.5),max_nfev=60)
        if not r.success:return None,mask,"fit_failed"
        e=np.linalg.norm(resid(r.x,p,q).reshape(-1,2),axis=1)
        return (r.x,float(np.median(e))),mask,"ok"
    except (ValueError,RuntimeError):
        return None,np.zeros(len(a),bool),"fit_failed"

def evaluate_estimate(unit,dt,focal,portrait,hold_ideal,hold_start,hold_end,w,h):
    pred=predict(hold_start,unit,dt,focal,portrait)
    e=np.linalg.norm(pred-hold_end,axis=1)
    center=(abs(hold_start[:,0])<=w/4)&(abs(hold_start[:,1])<=h/4)
    # Ideal image-plane rigid approximation evaluated on held-out stars,
    # independent of the source observations. No actual actuator model.
    tr,a=weighted_fit(hold_start[center],pred[center],np.ones(center.sum()))
    re=np.linalg.norm(hold_end-apply(hold_start,tr,a),axis=1)
    return {"prediction_median":float(np.median(e[center])),
            "prediction_p90":float(np.percentile(e[center],90)),
            "pred_budget_pass":bool(np.percentile(e[center],90)<=.5),
            "rigid_endpoint_median":float(np.median(re[center])),
            "rigid_endpoint_p90":float(np.percentile(re[center],90))}

def run_case(dec,focal,T,portrait,seed):
    # Stable independent random stream; explicit seed stored.
    code=seed+100*dec+10000*focal+1000000*T+100000000*int(portrait)
    rng=np.random.default_rng(code)
    w,h,f=geometry(focal,portrait)
    base=rng.uniform([-w*.46,-h*.46],[w*.46,h*.46],(N,2))
    flux=rng.uniform(1200,14500,N)
    # Dense double-star pairs excluded from the ideal stamp generator.
    # This is not a proven detector for crowded real star fields.
    near=cKDTree(base).query_pairs(3.); drop={j for i,j in near}
    keep=[i for i in range(N) if i not in drop]
    base,flux=base[keep],flux[keep]
    actual_f=focal*(1+rng.normal(0,.003))
    k=float(rng.normal(0,.0015))
    phone_dec=float(np.clip(dec+rng.normal(0,2.5 if seed<8 else 6.),-90,90))
    roll_err=rng.normal(0,1.5 if seed<8 else 5.)
    prior=Rotation.from_rotvec(np.array([0,0,math.radians(roll_err)])).apply(axis(phone_dec,portrait))
    # Separate held-out grid, never used for matching/fitting.
    gx,gy=np.meshgrid(np.linspace(-w*.46,w*.46,18),np.linspace(-h*.46,h*.46,18))
    hold=np.column_stack((gx.ravel(),gy.ravel()))
    hs=true_field(hold,0,dec,actual_f,portrait,k)
    he=true_field(hold,T,dec,actual_f,portrait,k)
    # Transient wind-induced displacement of the second pre-shot for some cases;
    # end-of-exposure field is stable. Such contamination should be rejected or
    # counted as a bad prediction, not silently removed with truth labels.
    first,ids1=catalog(true_field(base,0,dec,actual_f,portrait,k),flux,rng,w,h,seed,0)
    outputs={"A":evaluate_estimate(np.zeros(3),T,focal,portrait,hold,hs,he,w,h),
             "B":evaluate_estimate(prior,T,focal,portrait,hold,hs,he,w,h)}
    last={}
    for dt in (20.,40.):
        wind=np.zeros(2)
        if seed in (7,9):wind=rng.normal(0,.55,2)
        second,ids2=catalog(true_field(base,dt,dec,actual_f,portrait,k)+wind,flux,rng,w,h,seed,dt)
        measured=dt+rng.normal(0,.06 if seed<8 else .18)
        for mode in ("C","D"):
            if mode in last and last[mode]["accepted"]:continue
            p0=first if mode=="C" else predict(first,prior,measured,focal,portrait)
            ii,jj=associate(first,second,p0,22 if mode=="C" else 5)
            if len(ii)<15:
                last[mode]={"accepted":False,"reason":"insufficient_matches","pre_seconds":dt};continue
            out,mask,reason=fit(first[ii],second[jj],measured,focal,portrait,prior if mode=="D" else None)
            v={"accepted":False,"reason":reason,"pre_seconds":dt,"matches":int(len(ii)),"inliers":int(mask.sum())}
            if out is not None:
                unit,med=out
                v["fit_median"]=med
                v["extrapolated_fit_median"]=med*T/measured
                v["wrong_inliers"]=int(np.sum((ids1[ii[mask]]!=ids2[jj[mask]])|(ids1[ii[mask]]<0)))
                if med*T/measured<=.5:
                    v["accepted"]=True;v["reason"]="ok"
                    v.update(evaluate_estimate(unit,T,focal,portrait,hold,hs,he,w,h))
                else:v["reason"]="extrapolation_budget"
            last[mode]=v
    outputs.update(last)
    return {"dec":dec,"focal":focal,"duration":T,"portrait":portrait,"seed":seed,
            "rng_seed":code,"results":outputs}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/M1-03.json"))
    ap.add_argument("--quick",action="store_true")
    a=ap.parse_args()
    cases=list(itertools.product((0,45,75),(20,24),(60,120),(False,True),range(10)))
    if a.quick:cases=cases[:2]
    r=[run_case(*v) for v in cases]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(f"{len(r)} cases")
if __name__=="__main__": main()
