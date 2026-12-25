"""Synthetic multi-marker image-plane metrology, no camera communication."""
import argparse,json,itertools
from pathlib import Path
import numpy as np
from .nonideal import RADIUS

def marker_grid():
    x,y=np.meshgrid(np.linspace(-1500,1500,5),np.linspace(-1000,1000,5))
    return np.column_stack((x.ravel(),y.ravel()))

def render(p,z):
    a=z[:,2,None]/RADIUS;c=np.cos(a);s=np.sin(a)
    x,y=p.T
    return np.stack((c*x-s*y+z[:,0,None]-x,
                     s*x+c*y+z[:,1,None]-y),axis=-1)

def design(p):
    x,y=p.T
    return np.stack((np.column_stack((np.ones(len(p)),np.zeros(len(p)),-y/RADIUS)),
                     np.column_stack((np.zeros(len(p)),np.ones(len(p)),x/RADIUS))),axis=1)

def fit_frames(p,obs,valid,robust=True):
    """Small-angle pose estimates; absolute marker locations assumed known.
    Require broad marker coverage; invalid frames remain NaN, never imputed.
    """
    A=design(p)
    n=len(obs); obs=np.where(valid[:,:,None],obs,0.)
    coverage=(valid.sum(axis=1)>=15)&(valid[:,p[:,0]<0].sum(axis=1)>=4)&(valid[:,p[:,0]>0].sum(axis=1)>=4)&(valid[:,p[:,1]<0].sum(axis=1)>=4)&(valid[:,p[:,1]>0].sum(axis=1)>=4)
    z=np.full((n,3),np.nan)
    ix=np.flatnonzero(coverage)
    if not len(ix):return z
    v=valid[ix]; o=obs[ix]; w=v.astype(float)
    for iteration in range(5 if robust else 1):
        lhs=np.einsum('tm,mki,mkj->tij',w,A,A,optimize=True)
        rhs=np.einsum('tm,mki,tmk->ti',w,A,o,optimize=True)
        est=np.linalg.solve(lhs,rhs[...,None])[...,0]
        if robust:
            err=np.linalg.norm(o-np.einsum('mki,ti->tmk',A,est),axis=2)
            # 0.12 px Huber threshold is a declared synthetic test scale.
            w=v*np.minimum(1.,.12/np.maximum(err,1e-12))
    z[ix]=est
    return z

def truth(t,case):
    t=np.asarray(t)
    base=np.array([.4,-.25,.2])
    drift=np.array([.16,-.1,.12])
    amp=np.array([.06,.03,-.08])
    z=base+t[:,None]/60*drift + np.sin(2*np.pi*1.7*t[:,None]+.4)*amp
    if case=='static': z=np.tile(base,(len(t),1))
    if case=='pulse': z[:,0]+=.45*((t>=29.98)&(t<30.02))
    if case=='scale':
        # Nonrigid distortion injected separately in observations below.
        pass
    return z

def temporal(t,z):
    ok=np.isfinite(z).all(axis=1)
    if ok.sum()<10:raise ValueError('insufficient valid frames')
    q=t[ok]
    X=np.column_stack((np.ones(len(q)),q/60,np.sin(2*np.pi*1.7*q),np.cos(2*np.pi*1.7*q)))
    coef=np.linalg.lstsq(X,z[ok],rcond=None)[0]
    rem=z[ok]-X@coef
    return coef,rem

def simulate(case,hz,severity,seed):
    p=marker_grid()
    t=np.arange(60*hz+1)/hz
    rng=np.random.default_rng(seed)
    z=truth(t,case)
    obs=render(p,z)+rng.normal(0,.035,size=(len(t),len(p),2))
    if case=='scale':
        obs+=.25*(t[:,None,None]/60)*p[None,:,:]/RADIUS
    occlusion,outlier=severity
    valid=rng.random((len(t),len(p)))>=occlusion
    bad=rng.random(valid.shape)<outlier
    obs+=bad[:,:,None]*rng.normal(0,.8,size=obs.shape)
    if case=='pulse':valid[(t>=29.85)&(t<=30.15)]=False
    ret=[]
    for robust in (False,True):
        est=fit_frames(p,obs,valid,robust)
        ok=np.isfinite(est).all(axis=1)
        c,res=temporal(t,est)
        true_coef,_=temporal(t,z)
        pred=np.einsum('mki,ti->tmk',design(p),est[ok])
        residual=np.linalg.norm(obs[ok]-pred,axis=2)
        # Spatial residual of valid points, median across points then across frames.
        spatial=np.array([np.median(a[m]) for a,m in zip(residual,valid[ok])])
        # Detect nonrigid deviations via signed radial slope; robust median across markers.
        rad=p/RADIUS
        delta=obs[ok]-pred
        den=(rad**2).sum(axis=1)
        radial=(delta*rad).sum(axis=2)/np.where(den>0,den,1)
        spatial_slope=np.array([np.median(a[m & (den>.2)]) for a,m in zip(radial,valid[ok])])
        slope=np.linalg.lstsq(np.column_stack((np.ones(ok.sum()),t[ok]/60)),spatial_slope,rcond=None)[0][1]
        dev=est[ok]-z[ok]
        # Actual measurement error (not physical smear), roll at ROI corner.
        err=np.max(np.abs(dev),axis=1)
        ret.append(dict(case=case,hz=hz,occlusion=occlusion,outlier=outlier,seed=seed,robust=robust,
            coverage=float(ok.mean()),max_gap_s=float(np.max(np.diff(t[ok]))),
            pose_p95_px=float(np.percentile(err,95)),drift_max_error_px=float(np.max(abs(c[1]-true_coef[1]))),
            harmonic_max_error_px=float(np.max(abs(c[2:]-true_coef[2:]))),
            radial_est_px=float(slope),spatial_median_px=float(np.median(spatial)),
            residual_p95_px=float(np.percentile(np.max(abs(res),axis=1),95))))
    return ret

def alias_check():
    t=np.arange(301)/5
    hi=np.sin(2*np.pi*3*t+.2)
    lo=np.sin(2*np.pi*(5-3)*t+np.pi-.2)
    return float(np.max(abs(hi-lo)))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path,default=Path('results/IBIS-SIM-03.json'))
    a=ap.parse_args()
    severity=((0.,0.),(.10,.05),(.20,.20))
    rows=[row for args in itertools.product(('static','mixed','scale','pulse'),(5,20,50),severity,range(4)) for row in simulate(*args)]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(dict(rows=rows,alias_3hz_vs_2hz_at_5hz_max_diff=alias_check()),indent=2,allow_nan=False)+'\n')
    print(f'{len(rows)} method runs; {len(rows)//2} independent datasets')
if __name__=='__main__':main()
