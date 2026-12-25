"""Long-focal synthetic blind solving; catalog extracted from a separate public Tycho-2 index."""
import argparse,json,time
from pathlib import Path
import numpy as np
from .blind_solve import project_catalog,render,detect,solve_local,refine_pinhole

FIELDS=((83,-5),(150,20),(280,40))

def decode_native_xyz(raw,ranges,expected_count):
    limits=np.frombuffer(ranges,dtype='<f8')
    if len(limits)!=7 or not np.isfinite(limits).all() or limits[-1]<=0:raise ValueError('invalid KD scale')
    v=np.frombuffer(raw,dtype='<u4')
    if len(v)!=expected_count*3:raise ValueError('star count mismatch')
    xyz=v.reshape(-1,3).astype(float)/limits[-1]+limits[:3]
    if not np.isfinite(xyz).all() or np.max(abs(np.linalg.norm(xyz,axis=1)-1))>1e-6:
        raise ValueError('invalid unit vectors')
    return xyz

def decode_tycho_index(path):
    """Decode only the documented 4108-style native-endian star KD data."""
    from astropy.io import fits
    with fits.open(path,character_as_bytes=True) as h:
        starhead=next(x for x in h if x.header.get('AN_FILE')=='SKDT')
        if starhead.header.get('ENDIAN')!='04:03:02:01' or starhead.header.get('KDT_DATA')!='u32' or starhead.header.get('KDT_NDIM')!=3:
            raise ValueError('unsupported star KD layout')
        rg=next(x for x in h if x.header.get('TTYPE1')=='kdtree_range_stars')
        raw=next(x for x in h if x.header.get('TTYPE1')=='kdtree_data_stars')
        tag=next(x for x in h if x.header.get('AN_FILE')=='TAGALONG')
        xyz=decode_native_xyz(raw.data.tobytes(),rg.data.tobytes(),starhead.header['KDT_NDAT'])
        mag=np.asarray(tag.data['MAG'],float)
        if len(xyz)!=len(mag) or len(xyz)!=starhead.header['KDT_NDAT'] or not np.isfinite(xyz).all() or np.max(abs(np.linalg.norm(xyz,axis=1)-1))>1e-6:
            raise ValueError('star coordinates/tagalong mismatch')
    return xyz,mag

def prepare_fields(index,outdir):
    xyz,mag=decode_tycho_index(index)
    outdir.mkdir(parents=True,exist_ok=True)
    for i,(a,d) in enumerate(FIELDS):
        ar,dr=np.radians([a,d]);axis=np.array([np.cos(dr)*np.cos(ar),np.cos(dr)*np.sin(ar),np.sin(dr)])
        ok=(xyz@axis>=np.cos(np.radians(8)))&np.isfinite(mag)&(mag<=10.5)&(mag> -5)
        v=xyz[ok];ra=np.degrees(np.arctan2(v[:,1],v[:,0]))%360
        dec=np.degrees(np.arctan2(v[:,2],np.hypot(v[:,0],v[:,1])))
        np.savez(outdir/f'field-{i}.npz',ra=ra,dec=dec,mag=mag[ok])
        print(i,len(ra),int((mag[ok]<=6).sum()),flush=True)

def run_one(field_path,index_dir,field,focal,depth,index_mode,kind,seed):
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    import astrometry
    if depth not in ('bright','deep') or index_mode not in ('legacy','expanded') or kind not in ('normal','missing','distractors') or field not in range(3) or focal not in (200,500):raise ValueError('invalid benchmark factor')
    cat=np.load(field_path,allow_pickle=False);ra,dec,mag=cat['ra'],cat['dec'],cat['mag']
    a,d=FIELDS[field]
    xy,g=project_catalog(ra,dec,a,d,15,focal)
    g&=mag<=(6 if depth=='bright' else 10.5)
    img=render(xy[g],mag[g],seed,kind,stellar_mag_reference=6. if depth=='bright' else 10.)
    stars=detect(img)
    ids=(4111,4112) if index_mode=='legacy' else (4109,4110,4111,4112)
    indices=[Path(index_dir)/f'index-{i}.fits' for i in ids]
    row=dict(field=field,center_ra_deg=a,center_dec_deg=d,focal_mm=focal,depth=depth,index_mode=index_mode,kind=kind,
             stars_catalog=int(g.sum()),detected=len(stars),status='insufficient_stars',center_error_arcsec=None,pixel_residual_p90=None,refined_matches=0)
    if len(stars)<10:return row,None
    with astrometry.Solver(indices) as solver:m,status=solve_local(solver,stars,focal)
    row['status']=status
    if m is None:return row,None
    w,n=refine_pinhole(m,stars);row['refined_matches']=n
    truth=SkyCoord(a*u.deg,d*u.deg,frame='fk5',equinox='J2000')
    c=w.pixel_to_world(599.5,399.5)
    ref=SkyCoord(ra[g]*u.deg,dec[g]*u.deg,frame='fk5',equinox='J2000')
    px=np.column_stack(w.world_to_pixel(ref))
    err=float(c.separation(truth).arcsec)
    p90=float(np.percentile(np.linalg.norm(px-xy[g],axis=1),90))
    row.update(center_error_arcsec=err,pixel_residual_p90=p90,status='correct_candidate' if err<120 and p90<2 else 'wrong_candidate')
    ex=dict(width_px=1200,height_px=800,optical_center_xy_zero_based=[599.5,399.5],
            wcs_header={k:v for k,v in w.to_header().items()},detected_stars_xy=stars.tolist(),truth=truth.to_string(),orientation_uncertainty_deg=None)
    return row,ex

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--prepare-index',type=Path)
    p.add_argument('--fields-dir',type=Path,required=True)
    p.add_argument('--index-dir',type=Path)
    p.add_argument('--case',nargs=6)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    if a.prepare_index:prepare_fields(a.prepare_index,a.fields_dir);return
    if not a.case or a.index_dir is None or a.output is None:p.error('provide --case, --index-dir and --output')
    field,fo,depth,mode,kind,seed=a.case
    row,ex=run_one(a.fields_dir/f'field-{field}.npz',a.index_dir,int(field),float(fo),depth,mode,kind,int(seed))
    a.output.write_text(json.dumps(dict(row=row,example=ex),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
