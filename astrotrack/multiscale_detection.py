"""Matched-filter bank for synthetic star images; no sky/quality truth inputs."""
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.fft import rfft2,irfft2,next_fast_len

# Fixed before evaluation: round PSFs and centered elongated PSFs, 4 directions.
BANK=((1.05,0.,0.),(2.5,0.,0.),(3.5,0.,0.))+tuple(
    (sigma,length,angle) for sigma,length in ((1.05,8.),(2.5,8.),(1.05,12.))
    for angle in (0.,45.,90.,135.))

def kernel(sigma,length,angle,radius=18):
    y,x=np.mgrid[-radius:radius+1,-radius:radius+1]
    a=np.radians(angle)
    offsets=np.linspace(-length/2,length/2,max(1,int(np.ceil(length*4))+1))
    k=sum(np.exp(-((x-t*np.cos(a))**2+(y-t*np.sin(a))**2)/(2*sigma*sigma)) for t in offsets)
    k/=np.sqrt(np.sum(k*k))
    return k.astype(np.float32)

def detect_multiscale(image,threshold=5.5,max_stars=120):
    """Return ranked XY candidates from per-pixel maximum normalized filter score."""
    a=np.asarray(image,dtype=np.float32)
    if a.ndim!=2 or min(a.shape)<40 or not np.isfinite(a).all():raise ValueError('finite 2D image at least 40px required')
    if not np.isfinite(threshold) or threshold<=0 or max_stars<=0:raise ValueError('invalid detection parameters')
    med=np.median(a);noise=1.4826*np.median(abs(a-med))
    if noise<=0:return np.empty((0,2))
    a=(a-med)/noise;h,w=a.shape;r=18
    shape=(next_fast_len(h+2*r),next_fast_len(w+2*r))
    fa=rfft2(a,s=shape)
    best=np.full((h,w),-np.inf,np.float32)
    for sigma,length,angle in BANK:
        k=kernel(sigma,length,angle,r)
        response=irfft2(fa*rfft2(k,s=shape),s=shape)[r:r+h,r:r+w]
        np.maximum(best,response,out=best)
    mask=(best>=threshold)&(best==maximum_filter(best,size=7))
    mask[:r,:]=False;mask[-r:,:]=False;mask[:,:r]=False;mask[:,-r:]=False
    ys,xs=np.nonzero(mask)
    order=np.argsort(best[ys,xs])[::-1][:max_stars]
    out=[]
    for i in order:
        x,y=xs[i],ys[i]
        # 1D quadratic local peak fit (bounded to one pixel). No truth input.
        def delta(left,mid,right):
            d=left-2*mid+right
            return float(np.clip(.5*(left-right)/d,-.5,.5)) if d<0 else 0.
        out.append((x+delta(best[y,x-1],best[y,x],best[y,x+1]),
                    y+delta(best[y-1,x],best[y,x],best[y+1,x])))
    return np.array(out,float).reshape(-1,2)
