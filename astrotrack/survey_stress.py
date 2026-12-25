"""Real survey pixel stress; modified images are not real camera exposures."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from .real_fits import read_fits
from .blind_solve import detect,solve_local
from .multiscale_detection import detect_multiscale

VARIANTS=('raw','crop75','offcenter50','bin2','blur_noise','gradient','blank','gradient_corrected')
def transform(img,variant,seed=228):
    h,w=img.shape;x0=y0=0;b=1
    if variant=='crop75':
        x0=w//8;y0=h//8;img=img[y0:h-y0,x0:w-x0]
    elif variant=='offcenter50':
        x0=w//10;y0=h//5;img=img[y0:y0+h//2,x0:x0+w//2]
    elif variant=='bin2':
        b=2;img=img[:h//b*b,:w//b*b].reshape(h//b,b,w//b,b).mean(axis=(1,3))
    elif variant in ('blur_noise','gradient','blank','gradient_corrected'):
        rng=np.random.default_rng(seed);med=float(np.median(img));sigma=max(float(1.4826*np.median(abs(img-med))),1.)
        if variant=='blur_noise':img=gaussian_filter(img,1.1)+rng.normal(0,1.5*sigma,img.shape)
        elif variant in ('gradient','gradient_corrected'):
            img=img+np.linspace(-8*sigma,8*sigma,w)[None,:]
            if variant=='gradient_corrected':img=img-np.median(img,axis=0)[None,:]+np.median(img)
        else:img=np.full_like(img,med)
    elif variant!='raw':raise ValueError('unknown variant')
    return np.asarray(img,dtype=np.float32),dict(x0=x0,y0=y0,bin=b)
def reference_compare(cand,ref,w,h,mapping):
    x,y=np.meshgrid(np.linspace(.1*(w-1),.9*(w-1),5),np.linspace(.1*(h-1),.9*(h-1),5))
    x=x.ravel();y=y.ravel();b=mapping['bin'];origin=(b-1)/2
    sky=ref.pixel_to_world(mapping['x0']+b*x+origin,mapping['y0']+b*y+origin)
    c=cand.pixel_to_world(x,y);err=c.separation(sky).arcsec
    xy=np.column_stack(cand.world_to_pixel(sky));px=np.linalg.norm(xy-np.column_stack((x,y)),axis=1)
    if not np.isfinite(err).all() or not np.isfinite(px).all():raise ValueError('bad WCS')
    return dict(center_arcsec=float(err[12]),p90_px=float(np.percentile(px,90)),max_px=float(max(px)))
def dual_gate(a,b):
    # No survey reference available to this agreement gate; conditional only.
    if a.get('candidate_wcs') is None or b.get('candidate_wcs') is None:return 'unavailable',None
    from astropy.wcs import WCS
    from astropy.io.fits import Header
    ca=WCS(Header(a['candidate_wcs']));cb=WCS(Header(b['candidate_wcs']))
    x,y=np.meshgrid(np.linspace(.1*(a['width']-1),.9*(a['width']-1),5),np.linspace(.1*(a['height']-1),.9*(a['height']-1),5))
    x=x.ravel();y=y.ravel();sky=ca.pixel_to_world(x,y);xy=np.column_stack(cb.world_to_pixel(sky))
    e=np.linalg.norm(xy-np.column_stack((x,y)),axis=1)
    if not np.isfinite(e).all():return 'reject',None
    p=float(np.percentile(e,90))
    return ('agree_candidate' if p<=.5 else 'reject'),p
def run(path,index,variant,method):
    import astrometry
    data,ref,survey=read_fits(path);img,m=transform(data,variant);h,w=img.shape
    stars=detect(img) if method=='baseline' else detect_multiscale(img)
    row=dict(file=path.name,variant=variant,method=method,width=w,height=h,mapping=m,detected=len(stars),
             data_sha256=hashlib.sha256(np.asarray(data,dtype='<f4').tobytes()).hexdigest(),
             transformed_sha256=hashlib.sha256(np.asarray(img,dtype='<f4').tobytes()).hexdigest(),
             status='pending',candidate_wcs=None,reference=None)
    if len(stars)<10:return dict(row,status='insufficient_stars')
    focal=206264.806247*35.6/(w*12*m['bin'])
    with astrometry.Solver([Path(index)/f'index-{i}.fits' for i in (4109,4110,4111,4112)]) as solver:
        match,status=solve_local(solver,stars,focal,w)
    row['status']=status
    if match is not None:
        wc=match.astropy_wcs();metric=reference_compare(wc,ref,w,h,m)
        row.update(reference=metric,candidate_wcs=dict(wc.to_header(relax=True).items()),
          status='reference_consistent' if metric['center_arcsec']<120 and metric['p90_px']<2 else 'reference_inconsistent')
    return row
def main():
    p=argparse.ArgumentParser();p.add_argument('--image',type=Path,required=True);p.add_argument('--index',required=True)
    p.add_argument('--variant',choices=VARIANTS,required=True);p.add_argument('--method',choices=('baseline','multi'),required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    a.output.write_text(json.dumps(run(a.image,a.index,a.variant,a.method),allow_nan=False))
if __name__=='__main__':main()
