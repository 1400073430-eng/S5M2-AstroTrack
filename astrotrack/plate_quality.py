"""Controlled long-focal synthetic image-quality benchmark; not a sensor model."""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .blind_solve import project_catalog,detect,solve_local,refine_pinhole
from .deep_plate import FIELDS

# flux multiplier, additive sky noise sigma, PSF sigma pixels, line length pixels
PROFILES={
    'clean':(1.,2.,1.05,0.),
    'weak':(.20,2.,1.05,0.),
    'noisy':(1.,12.,1.05,0.),
    'defocus':(1.,2.,2.5,0.),
    'trail4':(1.,2.,1.05,4.),
    'trail12':(1.,2.,1.05,12.),
    'combined':(.20,8.,2.5,8.),
    'blank':(0.,8.,1.05,0.),
}

def render_quality(xy,mag,seed,profile,width=1200,height=800):
    """Preserve integrated flux under blur and centered, uniformly sampled trails."""
    flux_scale,noise,sigma,trail=PROFILES[profile]
    rng=np.random.default_rng(seed)
    im=rng.normal(100.,noise,(height,width)).astype(np.float32)
    if flux_scale==0:return im
    angle=rng.uniform(0,2*np.pi)
    axis=np.array([np.cos(angle),np.sin(angle)])
    offsets=(np.linspace(-trail/2,trail/2,max(1,int(np.ceil(trail*4))+1))[:,None]*axis
             if trail else np.zeros((1,2)))
    rad=int(np.ceil(5*sigma+trail/2))+1
    for (x,y),m in zip(xy,mag):
        ix,iy=int(x),int(y)
        xx,yy=np.meshgrid(np.arange(ix-rad,ix+rad+1),np.arange(iy-rad,iy+rad+1))
        psf=np.zeros_like(xx,dtype=float)
        for ox,oy in offsets:
            psf+=np.exp(-((xx-x-ox)**2+(yy-y-oy)**2)/(2*sigma*sigma))
        psf/=psf.sum()
        signal=flux_scale*min(5000.,160*10**(-.4*(m-10.)))*2*np.pi*1.05**2
        a,b=max(ix-rad,0),min(ix+rad+1,width)
        c,d=max(iy-rad,0),min(iy+rad+1,height)
        if a<b and c<d:im[c:d,a:b]+=signal*psf[c-iy+rad:d-iy+rad,a-ix+rad:b-ix+rad]
    return im

def match_detection(stars,truth,cutoff=2.):
    """Unique detection-to-nearest-truth association for synthetic diagnostic only."""
    if len(stars)==0 or len(truth)==0:return 0,None
    dist,idx=cKDTree(truth).query(stars)
    used=set();errors=[]
    for i in np.argsort(dist):
        if dist[i]>cutoff or idx[i] in used:continue
        used.add(idx[i]);errors.append(dist[i])
    return len(errors),float(np.percentile(errors,90)) if errors else None

def run_one(fields_dir,index_dir,field,focal,profile,seed):
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    import astrometry
    with np.load(Path(fields_dir)/f'field-{field}.npz',allow_pickle=False) as cat:
        ra,dec,mag=cat['ra'],cat['dec'],cat['mag']
    a,d=FIELDS[field];xy,g=project_catalog(ra,dec,a,d,15,focal)
    truth=xy[g] if profile!='blank' else np.empty((0,2))
    im=render_quality(xy[g],mag[g],seed,profile)
    stars=detect(im);n,centroid=match_detection(stars,truth)
    row=dict(field=field,focal_mm=focal,profile=profile,seed=seed,
             stars_catalog=len(truth),detected=len(stars),matched_detections=n,centroid_p90_px=centroid,
             status='insufficient_stars',center_error_arcsec=None,pixel_residual_p90=None,refined_matches=0)
    if len(stars)<10:return row
    with astrometry.Solver([Path(index_dir)/f'index-{i}.fits' for i in (4109,4110,4111,4112)]) as solver:m,status=solve_local(solver,stars,focal)
    row['status']=status
    if m is None:return row
    if profile=='blank':
        row['status']='wrong_candidate';return row
    w,n=refine_pinhole(m,stars);row['refined_matches']=n
    c=w.pixel_to_world(599.5,399.5)
    err=float(c.separation(SkyCoord(a*u.deg,d*u.deg,frame='fk5',equinox='J2000')).arcsec)
    ref=SkyCoord(ra[g]*u.deg,dec[g]*u.deg,frame='fk5',equinox='J2000')
    p90=float(np.percentile(np.linalg.norm(np.column_stack(w.world_to_pixel(ref))-xy[g],axis=1),90))
    row.update(center_error_arcsec=err,pixel_residual_p90=p90,status='correct_candidate' if err<120 and p90<2 else 'wrong_candidate')
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--case',nargs=4,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();f,fo,quality,s=a.case
    row=run_one(a.fields_dir,a.index_dir,int(f),float(fo),quality,int(s))
    a.output.write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
