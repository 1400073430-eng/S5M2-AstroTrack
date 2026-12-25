"""Paired baseline and multiscale blind solving with common rendered inputs."""
import argparse,json
from pathlib import Path
import numpy as np
from .blind_solve import project_catalog,detect,solve_local,refine_pinhole
from .deep_plate import FIELDS
from .plate_quality import render_quality,match_detection
from .multiscale_detection import detect_multiscale

def run(a):
    import astrometry
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    field,focal,profile,seed,method=a.case
    field,focal,seed=int(field),float(focal),int(seed)
    if method not in ('baseline','multiscale'):raise ValueError('invalid detector')
    with np.load(Path(a.fields_dir)/f'field-{field}.npz',allow_pickle=False) as cat:
        ra,dec,mag=cat['ra'],cat['dec'],cat['mag']
    center=FIELDS[field];xy,g=project_catalog(ra,dec,*center,15,focal)
    im=render_quality(xy[g],mag[g],seed,profile)
    truth=xy[g] if profile!='blank' else np.empty((0,2))
    stars=detect(im) if method=='baseline' else detect_multiscale(im)
    n,p=match_detection(stars,truth)
    row=dict(field=field,focal_mm=focal,profile=profile,seed=seed,method=method,
        catalog=len(truth),detected=len(stars),matched=n,centroid_p90_px=p,
        status='insufficient_stars',center_error_arcsec=None,pixel_residual_p90=None,refined_matches=0)
    # Save detection metrics before possibly slow solver.
    a.output.write_text(json.dumps(row,allow_nan=False))
    if len(stars)<10:return row
    with astrometry.Solver([Path(a.index_dir)/f'index-{i}.fits' for i in (4109,4110,4111,4112)]) as solver:m,status=solve_local(solver,stars,focal)
    row['status']=status
    if m is None:return row
    if profile=='blank':row['status']='wrong_candidate';return row
    w,n=refine_pinhole(m,stars);row['refined_matches']=n
    target=SkyCoord(center[0]*u.deg,center[1]*u.deg,frame='fk5',equinox='J2000')
    err=float(w.pixel_to_world(599.5,399.5).separation(target).arcsec)
    ref=SkyCoord(ra[g]*u.deg,dec[g]*u.deg,frame='fk5',equinox='J2000')
    p90=float(np.percentile(np.linalg.norm(np.column_stack(w.world_to_pixel(ref))-xy[g],axis=1),90))
    row.update(center_error_arcsec=err,pixel_residual_p90=p90,status='correct_candidate' if err<120 and p90<2 else 'wrong_candidate')
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--case',nargs=5,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();row=run(a);a.output.write_text(json.dumps(row,allow_nan=False))
if __name__=='__main__':main()
