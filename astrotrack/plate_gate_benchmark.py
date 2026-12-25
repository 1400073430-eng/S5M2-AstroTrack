"""Evaluate fixed quality screen on synthetic held-out seeds and negatives."""
import argparse,json
from pathlib import Path
import numpy as np
from .deep_plate import FIELDS
from .blind_solve import project_catalog
from .plate_quality import render_quality
from .plate_gate import solve_image

def run(a):
    import astrometry
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    field,focal,profile,seed=a.case;field,focal,seed=int(field),float(focal),int(seed)
    with np.load(Path(a.fields_dir)/f'field-{field}.npz',allow_pickle=False) as cat:
        ra,dec,mag=cat['ra'],cat['dec'],cat['mag']
    center=FIELDS[field];xy,g=project_catalog(ra,dec,*center,15,focal)
    rng=np.random.default_rng(seed+50000)
    if profile=='hot_gradient':
        img=render_quality(xy[g],mag[g],seed,'blank')
        img+=np.linspace(0,40,img.shape[1],dtype=np.float32)
        for _ in range(70):
            x,y=rng.integers(8,1192),rng.integers(8,792)
            img[y,x]+=rng.uniform(40,400)
    else:img=render_quality(xy[g],mag[g],seed,profile)
    with astrometry.Solver([Path(a.index_dir)/f'index-{i}.fits' for i in (4109,4110,4111,4112)]) as s:
        rec,w=solve_image(s,img,focal)
    row=dict(field=field,focal_mm=focal,profile=profile,seed=seed,**rec,center_error_arcsec=None,pixel_residual_p90=None,
        status='rejected')
    if w is not None:
        if profile in ('blank','hot_gradient'):row['status']='wrong_candidate';return row
        target=SkyCoord(center[0]*u.deg,center[1]*u.deg,frame='fk5',equinox='J2000')
        err=float(w.pixel_to_world(599.5,399.5).separation(target).arcsec)
        ref=SkyCoord(ra[g]*u.deg,dec[g]*u.deg,frame='fk5',equinox='J2000')
        p90=float(np.percentile(np.linalg.norm(np.column_stack(w.world_to_pixel(ref))-xy[g],axis=1),90))
        row.update(center_error_arcsec=err,pixel_residual_p90=p90,status='correct_candidate' if err<120 and p90<2 else 'wrong_candidate')
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--case',nargs=4,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();a.output.write_text(json.dumps(run(a),allow_nan=False))
if __name__=='__main__':main()
