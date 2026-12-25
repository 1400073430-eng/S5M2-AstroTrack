"""Local open-source blind sky-location solving with explicit local index files.
Synthetic benchmark renders catalog stars; no user photos or network at runtime.
"""
import argparse,itertools,json,time
from pathlib import Path
import numpy as np
from scipy.ndimage import label,find_objects

def project_catalog(ra,dec,center_ra,center_dec,roll,focal,width=1200,height=800):
    a,d=np.radians(ra),np.radians(dec)
    v=np.column_stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)))
    a,d,r=np.radians([center_ra,center_dec,roll])
    z=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
    x=np.array([np.sin(a),-np.cos(a),0.]);y=np.cross(z,x)
    x,y=np.cos(r)*x+np.sin(r)*y,-np.sin(r)*x+np.cos(r)*y
    q=v@np.column_stack((x,y,z));f=focal*width/35.6
    xy=np.column_stack((f*q[:,0]/np.where(q[:,2]==0,np.nan,q[:,2])+(width-1)/2,
                        f*q[:,1]/np.where(q[:,2]==0,np.nan,q[:,2])+(height-1)/2))
    valid=(q[:,2]>0)&np.isfinite(xy).all(axis=1)&(xy[:,0]>5)&(xy[:,0]<width-6)&(xy[:,1]>5)&(xy[:,1]<height-6)
    return xy,valid

def render(xy,mag,seed,kind='normal',width=1200,height=800,stellar_mag_reference=6.):
    rng=np.random.default_rng(seed);img=rng.normal(100.,2.,(height,width)).astype(np.float32)
    if kind=='blank':return img
    for j,(x,y) in enumerate(xy):
        if kind=='missing' and rng.random()<.35:continue
        ix,iy=int(x),int(y);xx,yy=np.meshgrid(np.arange(ix-4,ix+5),np.arange(iy-4,iy+5))
        amp=160*10**(-.4*(mag[j]-stellar_mag_reference))
        img[iy-4:iy+5,ix-4:ix+5]+=min(5000,amp)*np.exp(-((xx-x)**2+(yy-y)**2)/(2*1.05**2))
    if kind=='distractors':
        for i in range(30):
            x,y=rng.integers(6,width-6),rng.integers(6,height-6)
            xx,yy=np.meshgrid(np.arange(x-3,x+4),np.arange(y-3,y+4))
            img[y-3:y+4,x-3:x+4]+=rng.uniform(60,250)*np.exp(-((xx-x)**2+(yy-y)**2)/2)
    return img

def detect(img):
    a=np.asarray(img,float)
    if a.ndim!=2 or not np.isfinite(a).all():raise ValueError('finite grayscale image required')
    med=float(np.median(a));sigma=float(1.4826*np.median(abs(a-med)))
    mask=a>med+max(5*sigma,1.)
    labels,n=label(mask)
    out=[]
    for i,sl in enumerate(find_objects(labels),1):
        if sl is None:continue
        m=labels[sl]==i
        if m.sum()<3 or m.sum()>150:continue
        yy,xx=np.indices(m.shape)
        w=np.maximum(a[sl]-med,0)*m
        flux=w.sum()
        out.append((float(flux),float((xx*w).sum()/flux+sl[1].start),float((yy*w).sum()/flux+sl[0].start)))
    out.sort(reverse=True)
    return np.array([[x,y] for _,x,y in out[:120]],float).reshape(-1,2)

def solver_pixels(stars,origin='fits'):
    """Convert detector array XY (0-based) to solver FITS XY (1-based).
    
    'zero' is a historical regression-only option, not a recommended solve.
    """
    p=np.asarray(stars,float)
    if p.ndim!=2 or p.shape[1]!=2 or not np.isfinite(p).all():raise ValueError('finite Nx2 detections required')
    if origin=='fits':return p+1.
    if origin=='zero':return p.copy()
    raise ValueError('invalid origin')

def solve_local(solver,stars,focal=None,width=1200,*,solver_origin='fits'):
    """Always accept zero-based array detections; convert exactly once at API boundary."""
    import astrometry
    p=np.asarray(stars,float)
    if p.ndim!=2 or p.shape[1]!=2 or not np.isfinite(p).all():raise ValueError('finite Nx2 detections required')
    if len(p)<10:return None,'insufficient_stars'
    size=None
    if focal is not None:
        arcsec=np.degrees(35.6/(width*focal))*3600
        size=astrometry.SizeHint(arcsec*.8,arcsec*1.2)
    sol=solver.solve(stars=solver_pixels(p,solver_origin).tolist(),size_hint=size,position_hint=None,
                     solution_parameters=astrometry.SolutionParameters(sip_order=2,positional_noise_pixels=1.,
                         maximum_quads=40000,maximum_matches=4,
                         logodds_callback=lambda odds:astrometry.Action.STOP if odds[0]>100 else astrometry.Action.CONTINUE))
    if not sol.has_match():return None,'no_match'
    m=sol.best_match()
    return m,'candidate'

def refine_pinhole(match,stars,width=1200,height=800):
    """Refit a declared rectilinear synthetic image using only solver catalog matches."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from astropy.wcs import WCS
    from scipy.spatial import cKDTree
    from scipy.spatial.transform import Rotation
    from scipy.optimize import least_squares
    stars=np.asarray(stars,float)
    coords=SkyCoord([x.ra_deg for x in match.stars]*u.deg,[x.dec_deg for x in match.stars]*u.deg,frame='fk5',equinox='J2000')
    vec=coords.cartesian.xyz.value.T
    old=match.astropy_wcs()
    xy=np.column_stack(old.world_to_pixel(coords))
    center=np.array([(width-1)/2,(height-1)/2])
    tree=cKDTree(stars)
    def associate(p,cutoff):
        valid=np.isfinite(p).all(axis=1);idx=np.flatnonzero(valid)
        dist,j=tree.query(p[valid]);seen=set();a=[];b=[]
        for i in np.argsort(dist):
            if dist[i]>cutoff or j[i] in seen:continue
            a.append(idx[i]);b.append(j[i]);seen.add(j[i])
        return np.array(a,int),np.array(b,int)
    a,b=associate(xy,4.)
    if len(a)<10:return old,0
    f=206264.806247/match.scale_arcsec_per_pixel
    rays=np.column_stack(((stars[b]-center)/f,np.ones(len(b))))
    rays/=np.linalg.norm(rays,axis=1)[:,None]
    base=Rotation.align_vectors(vec[a],rays)[0]
    def fit(a,b,base,f):
        def res(v):
            rot=Rotation.from_rotvec(v[:3])*base
            r=rot.inv().apply(vec[a]);p=np.exp(v[3])*f*r[:,:2]/np.maximum(r[:,2,None],1e-9)+center
            return (p-stars[b]).ravel()
        opt=least_squares(res,np.zeros(4),loss='soft_l1',f_scale=.4,max_nfev=100)
        return Rotation.from_rotvec(opt.x[:3])*base,f*np.exp(opt.x[3])
    base,f=fit(a,b,base,f)
    for _ in range(2):
        v=base.inv().apply(vec)
        pred=v[:,:2]/np.where(v[:,2,None]>0,v[:,2,None],np.nan)*f+center
        a,b=associate(pred,2.)
        if len(a)<10:return old,0
        base,f=fit(a,b,base,f)
    mat=base.as_matrix();z=mat[:,2]
    ra=np.arctan2(z[1],z[0]);dec=np.arctan2(z[2],np.hypot(z[0],z[1]))
    east=np.array([-np.sin(ra),np.cos(ra),0.]);north=np.array([-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)])
    w=WCS(naxis=2);w.wcs.crpix=center+1;w.wcs.crval=[np.degrees(ra)%360,np.degrees(dec)]
    w.wcs.ctype=['RA---TAN','DEC--TAN'];w.wcs.radesys='FK5';w.wcs.equinox=2000.
    w.wcs.cd=np.degrees(np.stack((east@mat[:,:2],north@mat[:,:2]))/f)
    return w,len(a)

def benchmark(catalog,index_dir,cases=None):
    import astrometry
    from astropy.io import fits
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    with fits.open(catalog) as f:
        d=f[1].data;ra=np.array(d['RA']);dec=np.array(d['DEC']);mag=np.array(d['MAG'])
    indices=sorted(Path(index_dir).glob('index-41*.fits'))
    if not indices:raise ValueError('no local index files')
    rows=[];examples={}
    with astrometry.Solver(indices) as solver:
        cases=list(enumerate(itertools.product((24,35,50,100,200,500),((83,-5),(150,20),(280,40)),('normal','missing','distractors')))) if cases is None else cases
        for seed,(f,(a,d),kind) in cases:
            xy,good=project_catalog(ra,dec,a,d,15,f)
            im=render(xy[good],mag[good],seed,kind)
            stars=detect(im);start=time.perf_counter()
            m,status=solve_local(solver,stars,f)
            row=dict(focal_mm=f,truth_ra_deg=a,truth_dec_deg=d,kind=kind,stars_catalog=int(good.sum()),
                     detected=len(stars),elapsed_s=time.perf_counter()-start,status=status,center_error_arcsec=None,pixel_residual_p90=None,logodds=None)
            if m is not None:
                wcs,refined=refine_pinhole(m,stars)
                row['refined_matches']=refined
                c=wcs.pixel_to_world(599.5,399.5)
                # Demo catalog and 4100 indexes are FK5 J2000, not claimed ICRS.
                truth=SkyCoord(a*u.deg,d*u.deg,frame='fk5',equinox='J2000')
                row['center_error_arcsec']=float(c.separation(truth).arcsec)
                ref=SkyCoord(ra[good]*u.deg,dec[good]*u.deg,frame='fk5',equinox='J2000')
                px=np.column_stack(wcs.world_to_pixel(ref))
                row['pixel_residual_p90']=float(np.percentile(np.linalg.norm(px-xy[good],axis=1),90))
                row['logodds']=float(m.logodds)
                # For synthetic benchmark only: compare to generator truth.
                row['status']='correct_candidate' if row['center_error_arcsec']<120 and row['pixel_residual_p90']<2 else 'wrong_candidate'
                if kind=='normal' and 'example' not in examples:
                    examples['example']=dict(width_px=1200,height_px=800,optical_center_xy_zero_based=[599.5,399.5],
                        detected_stars_xy=stars.tolist(),wcs_header={k:v for k,v in wcs.to_header().items()},
                        known_synthetic_truth=dict(ra_deg=a,dec_deg=d,focal_mm=f),raw_certificate=None)
            rows.append(row);print(f,d,kind,good.sum(),len(stars),row['status'],row['center_error_arcsec'],flush=True)
        for f in (() if len(cases)==1 else (24,100)):
            stars=detect(render(np.empty((0,2)),np.empty(0),f,'blank'))
            m,st=solve_local(solver,stars,f)
            rows.append(dict(focal_mm=f,truth_ra_deg=None,truth_dec_deg=None,kind='blank',stars_catalog=0,detected=len(stars),elapsed_s=0.,status=st,center_error_arcsec=None,pixel_residual_p90=None,logodds=None))
    return rows,examples

def main():
    p=argparse.ArgumentParser()
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--catalog',type=Path,help='synthetic benchmark Tycho-2 FITS catalog')
    mode.add_argument('--image',type=Path,help='local grayscale FITS array or NPY')
    p.add_argument('--focal',type=float,help='optional full-frame focal length hint, no sky location hint')
    p.add_argument('--rectilinear-center-confirmed',action='store_true',help='use pinhole refit only if raw optical center and projection are confirmed')
    p.add_argument('--index-dir',type=Path,required=True)
    p.add_argument('--single',nargs=5,help='single benchmark seed focal RA DEC kind')
    p.add_argument('--output',type=Path,default=Path('results/M2-08.json'))
    a=p.parse_args()
    if a.image:
        import astrometry
        from astropy.io import fits
        if a.image.suffix.lower()=='.npy':img=np.load(a.image,allow_pickle=False)
        else:
            with fits.open(a.image) as fh:img=np.asarray(fh[0].data,float)
        stars=detect(img);h,w=img.shape
        if a.focal is not None and not 14<=a.focal<=500:p.error('focal hint out of current model range')
        indices=sorted(a.index_dir.glob('index-*.fits'))
        if not indices:p.error('no local index files')
        with astrometry.Solver(indices) as solver:m,st=solve_local(solver,stars,a.focal,w)
        output=dict(status=st,detected_count=len(stars),width_px=w,height_px=h,orientation_uncertainty_deg=None,
                    actual_camera_verified=False)
        if m is not None:
            wc,n=refine_pinhole(m,stars,w,h) if a.rectilinear_center_confirmed else (m.astropy_wcs(),0)
            output.update(wcs_header={k:v for k,v in wc.to_header().items()},refined_matches=n,logodds=float(m.logodds))
        a.output.parent.mkdir(parents=True,exist_ok=True)
        a.output.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
        print(output['status'],output['detected_count'],'detected stars');return
    if not a.single:p.error("use python -m scripts.run_plate_matrix for bounded matrix execution")
    cases=None
    if a.single:
        seed,fo,ra,dec,kind=a.single
        cases=[(int(seed),(float(fo),(float(ra),float(dec)),kind))]
    rows,e=benchmark(a.catalog,a.index_dir,cases)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(dict(rows=rows,**e),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
