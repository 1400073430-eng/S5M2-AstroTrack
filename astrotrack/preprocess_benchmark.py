"""Historical and independent synthetic backgrounds; no truth passed to preprocessor."""
import argparse,json,time
from pathlib import Path
import numpy as np
from .deep_plate import FIELDS
from .blind_solve import project_catalog,detect
from .multiscale_detection import detect_multiscale
from .plate_quality import render_quality,match_detection
from .plate_gate import solve_image
from .star_preprocess import preprocess

def contaminate(img,seed,kind):
    rng=np.random.default_rng(seed+50000)
    h,w=img.shape
    if kind=='historical':
        img+=np.linspace(0,40,w,dtype=np.float32)
    elif kind=='curved':
        y,x=np.mgrid[0:h,0:w];x=x/(w-1);y=y/(h-1)
        img+=np.asarray(45*x*x+30*np.exp(-((x-.7)**2+(y-.3)**2)/.10)+15*y,np.float32)
    else:raise ValueError('invalid contamination')
    hot=[]
    for _ in range(70):
        x,y=rng.integers(8,w-8),rng.integers(8,h-8)
        img[y,x]+=rng.uniform(40,400)
        hot.append((int(x),int(y)))
    return img,hot

def run(a):
    import astrometry
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    field,focal,profile,seed,kind=a.case;field,focal,seed=int(field),float(focal),int(seed)
    with np.load(Path(a.fields_dir)/f'field-{field}.npz',allow_pickle=False) as cat:
        ra,dec,mag=cat['ra'],cat['dec'],cat['mag']
    center=FIELDS[field];xy,g=project_catalog(ra,dec,*center,15,focal)
    img=render_quality(xy[g],mag[g],seed,profile)
    if kind!='none':img,hot=contaminate(img,seed,kind)
    else:hot=[]
    truth=xy[g] if profile!='blank' else np.empty((0,2))
    before=detect_multiscale(img);after_img,diag=preprocess(img)
    after=detect_multiscale(after_img)
    b,p=match_detection(before,truth);c,q=match_detection(after,truth)
    row=dict(field=field,focal_mm=focal,profile=profile,seed=seed,kind=kind,
        before_detected=len(before),after_detected=len(after),before_matched=b,after_matched=c,
        before_centroid_p90=p,after_centroid_p90=q,diagnostics=diag,synthetic_hot=len(hot),
        status='pending',route=None,center_error_arcsec=None,pixel_residual_p90=None)
    a.output.write_text(json.dumps(row,allow_nan=False))
    with astrometry.Solver([Path(a.index_dir)/f'index-{i}.fits' for i in (4109,4110,4111,4112)]) as solver:
        t=time.monotonic();rec,w=solve_image(solver,after_img,focal)
    row.update(route=rec['route'],gate=rec,gate_seconds=time.monotonic()-t,status='rejected')
    if w is not None:
        if profile=='blank':row['status']='wrong_candidate';return row
        target=SkyCoord(center[0]*u.deg,center[1]*u.deg,frame='fk5',equinox='J2000')
        err=float(w.pixel_to_world(599.5,399.5).separation(target).arcsec)
        ref=SkyCoord(ra[g]*u.deg,dec[g]*u.deg,frame='fk5',equinox='J2000')
        p90=float(np.percentile(np.linalg.norm(np.column_stack(w.world_to_pixel(ref))-xy[g],axis=1),90))
        row.update(center_error_arcsec=err,pixel_residual_p90=p90,status='correct_candidate' if err<120 and p90<2 else 'wrong_candidate')
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--case',nargs=5,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();a.output.write_text(json.dumps(run(a),allow_nan=False))
if __name__=='__main__':main()
