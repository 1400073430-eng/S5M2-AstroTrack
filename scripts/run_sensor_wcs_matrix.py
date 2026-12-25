"""Real RAW geometry, real DSS WCS algebra, synthetic posture/time pairing."""
import argparse,json,itertools
from pathlib import Path
import numpy as np
from astrotrack.raw_ingest import read_raw
from astrotrack.sensor_wcs import preview_to_full,full_to_preview,lift_wcs,pose_input
from astrotrack.wcs_pose import synthetic_header,adapt
from astrotrack.pose_record import quat

def grid(wh):
    x,y=np.meshgrid(np.linspace(0,wh[0]-1,9),np.linspace(0,wh[1]-1,7))
    return np.column_stack((x.ravel(),y.ravel()))

def wcs_metrics(w,info):
    p=grid(info['preview_wh']);f=preview_to_full(p,info);out=lift_wcs(w,info)
    sky=w.pixel_to_world(*p.T);alt=out.pixel_to_world(*f.T)
    rt=full_to_preview(f,info)
    inverse=np.column_stack(out.world_to_pixel(sky))
    return dict(points=len(p),max_forward_arcsec=float(max(sky.separation(alt).arcsec)),
        max_inverse_full_px=float(max(np.linalg.norm(inverse-f,axis=1))),
        max_affine_roundtrip_px=float(max(np.linalg.norm(rt-p,axis=1))))

def mapped_info(width,height,step,margin):
    origin=(step-1)/2
    return dict(preview_wh=[width,height],raw_visible_wh=[width*step,height*step],
      mapping=dict(raw_full_wh=[width*step+margin[0]+8,height*step+margin[1]+8],
          raw_visible_origin_full_xy=list(margin),raw_crop_wh=[width*step,height*step],raw_xy_step=step,
          raw_xy_origin=[origin,origin],raw_xy_origin_full=[origin+margin[0],origin+margin[1]],
          axis_layout='raw_x_right_y_down',orientation_applied=False))

def main():
    from astropy.io.fits import Header
    from astropy.wcs import WCS
    p=argparse.ArgumentParser();p.add_argument('--raw-dir',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('results/M2-16.json'));a=p.parse_args()
    raw_rows=[];wcs_rows=[];pose_rows=[]
    for fn in sorted(a.raw_dir.glob('*.RW2')):
        for b in (1,2,5):
            img,info=read_raw(fn,b);p0=grid(info['preview_wh'])
            f=preview_to_full(p0,info)
            err=float(max(np.linalg.norm(full_to_preview(f,info)-p0,axis=1)))
            raw_rows.append(dict(file=fn.name,bin=b,info=info,roundtrip_px=err))
            # These are hypothetical WCS attached to real geometry only, not real RAW sky solutions.
            for seed in (0,1,2):
                d,truth,focal=synthetic_header('normal',seed)
                w=WCS(Header(d['wcs_header']))
                step=info['mapping']['raw_xy_step']
                wh=info['preview_wh'];w.wcs.crpix=np.array([(wh[0]+1)/2,(wh[1]+1)/2])
                w.wcs.cd=w.wcs.cd*step;w.pixel_shape=tuple(wh)
                center=preview_to_full([(wh[0]-1)/2,(wh[1]-1)/2],info)
                indata=pose_input(w,info,center,center_provenance='synthetic center; real RAW geometry only',source_kind='synthetic_wcs',
                      site=d['site'],clock_record=d['clock_record'],event=d['event'])
                r=adapt(indata);e=None
                if r['status']=='pose_candidate':
                    z=quat(r['reference']['quaternion_wxyz']).as_matrix()[:,2]
                    e=float(np.degrees(np.arctan2(np.linalg.norm(np.cross(z,truth)),z@truth)))
                pose_rows.append(dict(file=fn.name,bin=b,focal_mm=focal,status=r['status'],reason=r.get('reason'),center_error_deg=e,
                    certificate_status=r.get('certificate_status'),actual_camera_verified=r.get('actual_camera_verified')))
    d=json.loads(Path('results/M2-14.json').read_text())['rows']
    for r,step,margin in itertools.product(d,(2,4,10),((0,0),(16,6))):
        w=WCS(Header(r['candidate_wcs']));w.pixel_shape=(r['width'],r['height'])
        info=mapped_info(r['width'],r['height'],step,margin)
        wcs_rows.append(dict(file=r['file'],method=r['method'],step=step,margin=list(margin),**wcs_metrics(w,info)))
    a.output.write_text(json.dumps(dict(raw=raw_rows,wcs=wcs_rows,pose=pose_rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
