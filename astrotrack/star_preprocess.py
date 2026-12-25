"""Detection-only grayscale background estimation and isolated hot-pixel masking.

Not a RAW calibration or image restoration tool; do not overwrite science data.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import median_filter,maximum_filter

def local_background(a,tile=64):
    a=np.asarray(a,dtype=np.float32)
    if a.ndim!=2 or min(a.shape)<tile*2 or tile<8 or not np.isfinite(a).all():
        raise ValueError('finite two-dimensional image and at least two tiles per axis required')
    h,w=a.shape
    # Balanced tiles prevent a tiny last tile from dominating edge interpolation.
    ye=np.linspace(0,h,int(np.ceil(h/tile))+1,dtype=int)
    xe=np.linspace(0,w,int(np.ceil(w/tile))+1,dtype=int)
    yc=(ye[1:]+ye[:-1]-1)/2;xc=(xe[1:]+xe[:-1]-1)/2
    med=np.array([[np.median(a[y0:y1,x0:x1]) for x0,x1 in zip(xe[:-1],xe[1:])]
                  for y0,y1 in zip(ye[:-1],ye[1:])],dtype=np.float32)
    fn=RegularGridInterpolator((yc,xc),med,bounds_error=False,fill_value=None)
    yy,xx=np.indices(a.shape,sparse=True)
    return fn((yy,xx)).astype(np.float32)

def preprocess(a,tile=64):
    """Return a separate residual array and diagnostics, never mutate input."""
    a=np.asarray(a,dtype=np.float32)
    bg=local_background(a,tile)
    resid=a-bg
    sigma=float(1.4826*np.median(abs(resid-np.median(resid))))
    if sigma<=0:return resid,dict(background_span=float(np.ptp(bg)),noise_sigma=sigma,isolated_pixels=0)
    neigh=maximum_filter(resid,footprint=np.array([[1,1,1],[1,0,1],[1,1,1]],bool),mode='reflect')
    # Require an unusually high, isolated peak. Broad/elongated sources survive.
    mask=(resid>8*sigma)&(neigh<np.maximum(3*sigma,.25*resid))
    corrected=resid.copy()
    corrected[mask]=median_filter(resid,size=3,mode='reflect')[mask]
    return corrected,dict(background_span=float(np.ptp(bg)),noise_sigma=sigma,isolated_pixels=int(mask.sum()))
