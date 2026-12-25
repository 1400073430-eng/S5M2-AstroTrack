"""E03 synthetic pixel-integrated PSF/trail metrology. No real RAW input."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.optimize import least_squares

Y,X=np.mgrid[-5:6,-5:6].astype(float)
GREEN=((X+Y)%2==0)
FULL_WELL=4095.
Q,W=np.polynomial.legendre.leggauss(9)
Q=Q/2;W=W/2

def model(x,y,cx,cy,sigma,dx=0.,dy=0.):
    """Gaussian pixel integral, Gauss-Legendre uniform trail convolution."""
    ux=cx+Q*dx;uy=cy+Q*dy
    px=ndtr((x[:,None]+.5-ux)/sigma)-ndtr((x[:,None]-.5-ux)/sigma)
    py=ndtr((y[:,None]+.5-uy)/sigma)-ndtr((y[:,None]-.5-uy)/sigma)
    return (px*py)@W

def truth(cx,cy,sigma,length,angle,shape):
    """Independent midpoint subpixel integration and independent motion samples."""
    xx=X.ravel()[:,None,None];yy=Y.ravel()[:,None,None]
    sp=(np.arange(7)+.5)/7-.5
    if shape=="linear":
        u=(np.arange(61)+.5)/61-.5
    elif shape=="step":
        u=np.r_[-np.ones(31)*.5,np.ones(30)*.5]
    elif shape=="dwell":
        u=np.r_[-np.ones(49)*.5,np.ones(12)*.5]
    else:raise ValueError(shape)
    dx=length*np.cos(angle);dy=length*np.sin(angle)
    a=np.exp(-((xx+sp[None,:,None]-cx-dx*u[None,None,:])/sigma)**2/2).mean(axis=1)
    b=np.exp(-((yy+sp[None,:,None]-cy-dy*u[None,None,:])/sigma)**2/2).mean(axis=1)
    return (a*b).mean(axis=1).reshape(X.shape)/(2*np.pi*sigma*sigma)

def observe(rng,psf,flux,gradient,hot):
    dark=np.full(X.shape,15.)
    dark[hot]=600
    bg=55+.7*gradient*X+gradient*Y
    expected=np.maximum(1,flux*psf+dark+bg)
    raw=rng.poisson(expected)+rng.normal(0,2.5,X.shape)
    darks=np.stack([rng.poisson(dark)+rng.normal(0,2.5,X.shape) for _ in range(4)])
    mean=darks.mean(0)
    valid=(mean<np.median(mean)+100)&(raw<.8*FULL_WELL)
    # Prefer reject saturated core, rather than hiding a possible biased measurement.
    sat=bool(np.any((raw>=.8*FULL_WELL)&(X*X+Y*Y<=9)))
    return raw-mean,np.sqrt(np.maximum(raw,1)+6.25+np.maximum(mean,1)/4+6.25/4),valid,sat

def initial(data,ok):
    z=np.where(ok,np.maximum(data-np.median(data[ok]),0),0)
    flux=max(float(z.sum()),100)
    # Core moment seed, ignoring hot/invalid pixels.
    z=np.where(X*X+Y*Y<=9,z,0)
    total=max(float(z.sum()),1)
    cx=float((z*X).sum()/total);cy=float((z*Y).sum()/total)
    dx=X-cx;dy=Y-cy
    cov=np.array([[(z*dx*dx).sum(),(z*dx*dy).sum()],
                  [(z*dx*dy).sum(),(z*dy*dy).sum()]])/total
    _,v=np.linalg.eigh(cov)
    return np.clip(cx,-1,1),np.clip(cy,-1,1),flux,float(np.median(data[ok])),v[:,-1]

def estimate(ref,exposed,mode):
    ry,rn,rm,rs=ref;ly,ln,lm,ls=exposed
    if rs or ls:return {"valid":False,"reason":"saturation"}
    sample=GREEN if mode=="green" else np.ones_like(GREEN)
    rm=rm&sample;lm=lm&sample
    if min(rm.sum(),lm.sum())<30:return {"valid":False,"reason":"masked"}
    def fit_one(data,noise,ok,short,sigma=None):
        x,y=X[ok],Y[ok];z=data[ok];n=noise[ok]
        cx,cy,amp,bg,direction=initial(data,ok)
        # Explicit parameters: centroid, flux, planar background and shape.
        def residual(q):
            cx,cy,amp,b,gx,gy=q[:6]
            if short: ps=model(x,y,cx,cy,q[6])
            else: ps=model(x,y,cx,cy,sigma,q[6],q[7])
            return (amp*ps+b+gx*x+gy*y-z)/n
        l=[-2,-2,0,-100,-20,-20];u=[2,2,50000,300,20,20]
        start=[cx,cy,min(amp*(2 if mode=="green" else 1),40000),np.clip(bg,-90,290),0.,0.]
        if short:
            return least_squares(residual,start+[.85],bounds=(l+[.35],u+[1.8]),x_scale='jac',max_nfev=75)
        # Two independent angle starts prevent an accidental zero-length stationary solution.
        results=[]
        for vec in (direction,np.array([-direction[1],direction[0]])):
            results.append(least_squares(residual,start+list(vec*.65),
                          bounds=(l+[-3,-3],u+[3,3]),x_scale='jac',max_nfev=80))
        return min(results,key=lambda r:r.cost)
    try:
        s=fit_one(ry,rn,rm,True)
        if not s.success:return {"valid":False,"reason":"ref_fit"}
        sigma=float(s.x[6])
        l=fit_one(ly,ln,lm,False,sigma)
        if not l.success:return {"valid":False,"reason":"trail_fit"}
        length=float(np.linalg.norm(l.x[6:8]))
        chi=float(2*l.cost/(lm.sum()-len(l.x)))
        # Report asymmetry of standardized residuals alongside lack-of-fit.
        z=l.fun;centered=z-z.mean();skew=float(np.mean(centered**3)/(np.mean(centered**2)**1.5+1e-12))
        return {"valid":True,"length":length,"sigma":sigma,"chi2":chi,"residual_skew":skew,
                "nonuniform_flag":bool(chi>1.6 or abs(skew)>1.0)}
    except (ValueError,RuntimeError,np.linalg.LinAlgError):
        return {"valid":False,"reason":"fit_exception"}

def run_case(length,angle_deg,sigma,flux,seed,shape):
    code=seed+100*round(length*10)+10000*angle_deg+1000000*round(sigma*100)+100000000*int(flux)+{"linear":0,"step":2_000_000_000_000,"dwell":4_000_000_000_000}[shape]
    rng=np.random.default_rng(code)
    phase=rng.uniform(-.5,.5,2);short_phase=rng.uniform(-.5,.5,2)
    hot=tuple(rng.integers(0,11,2))
    ref=observe(rng,truth(*short_phase,sigma,0,0,"linear"),8000,1.3,hot)
    long=observe(rng,truth(*phase,sigma,length,np.deg2rad(angle_deg),shape),flux,2.1,hot)
    return {"truth_length":length,"angle":angle_deg,"truth_sigma":sigma,"flux":flux,"seed":seed,
            "shape":shape,"rng_seed":code,"out":{m:estimate(ref,long,m) for m in ("all_neutral","green")}}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/E03-01.json"))
    ap.add_argument("--quick",action="store_true")
    a=ap.parse_args()
    cases=list(itertools.product((0.,.5,1.,1.5,2.),(0,30,60,90),(.65,1.),(3000,9500),range(4),("linear",)))
    nonlinear=list(itertools.product((1.,1.5,2.),(0,45),(.65,1.),(3000,9500),range(3),("step","dwell")))
    if a.quick:cases=cases[:4];nonlinear=nonlinear[:2]
    r=[run_case(*c) for c in cases+nonlinear]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(f"{len(cases)} linear + {len(nonlinear)} nonuniform; {2*len(r)} fits")
if __name__=="__main__":main()
