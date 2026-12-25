"""Blind solve real survey images, compare only afterwards with supplied WCS.

No assumption of camera optics; no pinhole refit and no header-derived sky hint.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from .blind_solve import detect,solve_local
from .multiscale_detection import detect_multiscale
from .star_preprocess import preprocess

def read_fits(path):
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(path,memmap=False) as h:
        data=np.array(h[0].data,dtype=np.float32,copy=True)
        w=WCS(h[0].header).celestial
        survey=h[0].header.get('SURVEY')
    if data.ndim!=2 or min(data.shape)<128 or not np.isfinite(data).all():raise ValueError('finite 2D primary FITS image required')
    if not w.has_celestial or w.pixel_n_dim!=2:raise ValueError('reference celestial WCS required')
    return data,w,survey

def compare_wcs(cand,ref,width,height):
    """25-point independent reference comparison, all in original FITS pixel coordinates."""
    x,y=np.meshgrid(np.linspace(.1*(width-1),.9*(width-1),5),np.linspace(.1*(height-1),.9*(height-1),5))
    sky=ref.pixel_to_world(x.ravel(),y.ravel())
    cp=cand.pixel_to_world(x.ravel(),y.ravel())
    err=cp.separation(sky).arcsec
    p=np.column_stack(cand.world_to_pixel(sky));e=np.linalg.norm(p-np.column_stack((x.ravel(),y.ravel())),axis=1)
    if not np.isfinite(err).all() or not np.isfinite(e).all():raise ValueError('nonfinite WCS comparison')
    return dict(center_arcsec=float(err[12]),angular_p90_arcsec=float(np.percentile(err,90)),
        angular_max_arcsec=float(max(err)),pixel_p90=float(np.percentile(e,90)),pixel_max=float(max(e)))

def solver_pixels(stars,origin):
    p=np.asarray(stars,float)
    if p.ndim!=2 or p.shape[1]!=2 or not np.isfinite(p).all():raise ValueError("finite Nx2 star coordinates required")
    if origin=="fits":return p+1.
    if origin=="zero":return p.copy()
    raise ValueError("invalid origin")

def run(a):
    import astrometry
    img,ref,survey=read_fits(a.image);h,w=img.shape
    data=img;diag=None
    if a.method.startswith('prep'):data,diag=preprocess(img)
    stars=detect_multiscale(data) if a.method.endswith('multi') else detect(data)
    row=dict(file=a.image.name,sha256=hashlib.sha256(a.image.read_bytes()).hexdigest(),survey=survey,width=w,height=h,
           method=a.method,solver_input_origin=a.origin,scale_hint_arcsec_per_px=a.scale,detected=len(stars),preprocess=diag,status='pending',
           reference_metrics=None,logodds=None)
    a.output.write_text(json.dumps(row,allow_nan=False))
    # Scale from caller's acquisition setting, never from reference header.
    equivalent_focal=206264.806247*35.6/(w*a.scale)
    with astrometry.Solver([Path(a.index_dir)/f'index-{i}.fits' for i in (4109,4110,4111,4112)]) as solver:
        match,status=solve_local(solver,solver_pixels(stars,a.origin),equivalent_focal,w)
    row['status']=status
    if match is None:return row
    wc=match.astropy_wcs()
    metrics=compare_wcs(wc,ref,w,h)
    row.update(reference_metrics=metrics,logodds=float(match.logodds),
        status='reference_consistent' if metrics['center_arcsec']<120 and metrics['pixel_p90']<2 else 'reference_inconsistent',
        candidate_wcs={k:v for k,v in wc.to_header(relax=True).items()})
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--image',type=Path,required=True)
    p.add_argument('--index-dir',required=True);p.add_argument('--method',choices=['raw-baseline','raw-multi','prep-baseline','prep-multi'],required=True)
    p.add_argument('--origin',choices=['fits','zero'],default='fits',help='FITS one-based by default; zero only for historical comparison');p.add_argument('--scale',type=float,required=True,help='caller supplied nominal arcsec per pixel');p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    if not np.isfinite(a.scale) or a.scale<=0:p.error('positive scale required')
    a.output.write_text(json.dumps(run(a),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
