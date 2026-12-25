"""Offline WCS-to-camera pose candidate. Astropy is optional, no network at runtime."""
import argparse,json,math,warnings,itertools
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from .pose_record import wxyz
from .pose_calibration import angle_deg
from .time_bridge import bridge,ns,NS

def enu(az,alt):
    a,h=np.radians(az),np.radians(alt)
    return np.stack((np.sin(a)*np.cos(h),np.cos(a)*np.cos(h),np.sin(h)),axis=-1)

def unit(x):
    n=np.linalg.norm(x)
    if not np.isfinite(n) or n<1e-12:raise ValueError('degenerate_tangent')
    return x/n

def ray_frame(rays):
    """Five local ENU rays in order center, +x, -x, +y, -y."""
    p=np.asarray(rays,float)
    if p.shape!=(5,3) or not np.isfinite(p).all():raise ValueError('invalid_rays')
    z=unit(p[0]);dx=p[1]-p[2];dy=p[3]-p[4]
    x=unit(dx-z*(z@dx));y=unit(dy-z*(z@dy))
    parity=float(np.cross(x,y)@z)
    if parity<=0:raise ValueError('mirrored_pixel_axes')
    skew=float(x@y)
    if abs(skew)>.02:raise ValueError('nonorthogonal_local_pixel_axes')
    m=np.column_stack((x,y,z));u,_,vt=np.linalg.svd(m)
    o=u@vt
    if np.linalg.det(o)<0:raise ValueError('improper_frame')
    return o,skew,parity

def adapt(data):
    """Return a local orientation estimate, never independently certifies it."""
    from astropy import units as u
    from astropy.coordinates import AltAz,EarthLocation
    from astropy.io.fits import Header
    from astropy.time import Time
    from astropy.utils import iers
    from astropy.wcs import WCS
    try:
        if data.get('schema_version')!=1 or data.get('pixel_layout')!='raw_x_right_y_down':
            raise ValueError('raw_pixel_layout_not_confirmed')
        if data.get('source_kind') not in ('external_solved_wcs','synthetic_wcs'):raise ValueError('source_not_declared')
        w,h=data['width_px'],data['height_px']
        if type(w)!=int or type(h)!=int or min(w,h)<100:raise ValueError('invalid_dimensions')
        cx,cy=map(float,data['optical_center_xy_zero_based'])
        if not 32<=cx<w-32 or not 32<=cy<h-32:raise ValueError('optical_center_outside_safe_region')
        header=data['wcs_header']
        if not (header.get('RADESYS')=='ICRS' or (header.get('RADESYS')=='FK5' and header.get('EQUINOX')==2000.0)) or header.get('CTYPE1') not in ('RA---TAN','RA---TAN-SIP') or header.get('CTYPE2') not in ('DEC--TAN','DEC--TAN-SIP'):
            raise ValueError('explicit_ICRS_or_FK5_J2000_TAN_required')
        if header.get('NAXIS1',w)!=w or header.get('NAXIS2',h)!=h:raise ValueError('dimensions_mismatch')
        site=data['site'];lat=float(site['latitude_deg']);lon=float(site['longitude_deg_east']);height=float(site['height_m'])
        if not all(map(math.isfinite,(lat,lon,height))) or not -90<=lat<=90 or not -180<=lon<=180 or not -500<=height<=10000:
            raise ValueError('invalid_explicit_site')
        event=data['event'];tr=bridge(data['clock_record'],event)
        if tr['status']!='bounded':return {'status':'unavailable','reason':'utc_'+tr['status']}
        utc=ns(tr['utc_center_ns']);whole,frac=divmod(utc,NS)
        with warnings.catch_warnings(record=True) as alerts:
            warnings.simplefilter('always')
            # No background IERS download; degraded or warned transforms are withheld.
            with iers.conf.set_temp('auto_download',False),iers.conf.set_temp('iers_degraded_accuracy','error'):
                obstime=Time(whole,frac/NS,format='unix',scale='utc')
                frame=AltAz(obstime=obstime,location=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,height*u.m),pressure=0*u.hPa)
                wcs=WCS(Header(header))
                if wcs.pixel_n_dim!=2 or wcs.world_n_dim!=2 or not wcs.has_celestial:raise ValueError('not_2D_celestial_WCS')
                frames=[];skews=[];parities=[];altitude=None
                for step in (8,32):
                    points=np.array([[cx,cy],[cx+step,cy],[cx-step,cy],[cx,cy+step],[cx,cy-step]])
                    sky=wcs.pixel_to_world(points[:,0],points[:,1])
                    aa=sky.transform_to(frame)
                    if not np.isfinite(aa.alt.deg).all() or np.min(aa.alt.deg)<20:
                        return {'status':'unavailable','reason':'low_altitude_or_invalid_transform'}
                    a,sk,pa=ray_frame(enu(aa.az.deg,aa.alt.deg))
                    frames.append(a);skews.append(sk);parities.append(pa);altitude=float(aa.alt.deg[0])
        if alerts:return {'status':'unavailable','reason':'astropy_transform_warning','warning_types':sorted({type(x.message).__name__ for x in alerts})}
        difference=float(angle_deg(frames[0],frames[1]))
        if difference>.01:return {'status':'unavailable','reason':'local_step_disagreement','difference_deg':difference}
        # Only an independently supplied *combined* bound covering solution,
        # raw optical centre, epoch/site, atmosphere and transform may populate it.
        cert=data.get('combined_orientation_certificate')
        bound=None
        if cert is not None:
            if not isinstance(cert,dict) or cert.get('covers')!=['solution','optical_center','site','epoch','atmosphere','transform'] or not isinstance(cert.get('provenance'),str) or not cert['provenance'].strip():
                raise ValueError('incomplete_combined_certificate')
            bound=cert.get('bound_deg')
            if not isinstance(bound,(int,float)) or isinstance(bound,bool) or not math.isfinite(bound) or not 0<=bound<=180:raise ValueError('invalid_combined_bound')
        ref=dict(session_id=event['session_id'],mono_ns=event['mono_ns'],event_uncertainty_ns=event['event_uncertainty_ns'],
                 frame='camera_to_enu_true',source_kind='synthetic_independent_reference' if data['source_kind']=='synthetic_wcs' else 'independent_star_orientation',
                 quaternion_wxyz=wxyz(Rotation.from_matrix(frames[0])),orientation_uncertainty_deg=bound)
        return dict(status='pose_candidate',reference=ref,center_altitude_deg=altitude,utc_radius_ns=tr['utc_radius_ns'],
                    step_difference_deg=difference,local_skew_max=max(abs(x) for x in skews),local_parity_min=min(parities),
                    certificate_status='missing' if bound is None else 'declared_not_independently_verified',
                    actual_camera_verified=False)
    except (ValueError,TypeError,KeyError,OverflowError) as e:
        return {'status':'invalid','reason':str(e)[:180]}

def synthetic_header(case,seed):
    from astropy import units as u
    from astropy.coordinates import SkyCoord,AltAz,EarthLocation
    from astropy.time import Time
    from astropy.utils import iers
    rng=np.random.default_rng(seed);lat=35.;lon=0.;height=50.
    # Known historical synthetic date, within bundled IERS table.
    utc_sec=1735689600
    with iers.conf.set_temp('auto_download',False):
        frame=AltAz(obstime=Time(utc_sec,format='unix',scale='utc'),location=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,height*u.m),pressure=0*u.hPa)
        center=SkyCoord(az=rng.uniform(0,360)*u.deg,alt=(10 if case=='low_altitude' else rng.uniform(30,80))*u.deg,frame=frame)
        sky=center.icrs
    f=(24,100,500)[seed%3];scale=np.degrees(0.005933333333/f)
    a=rng.uniform(-np.pi,np.pi);cd=-scale*np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    if case=='mirror':cd[:,0]*=-1
    if case=='shear':cd[:,1]+=.1*cd[:,0]
    w,h=6000,4000;cx,cy=(w-1)/2,(h-1)/2;s='synthetic-wcs-session'
    hd=dict(NAXIS=2,NAXIS1=w,NAXIS2=h,CTYPE1='RA---TAN',CTYPE2='DEC--TAN',RADESYS='ICRS',CUNIT1='deg',CUNIT2='deg',
            CRVAL1=float(sky.ra.deg),CRVAL2=float(sky.dec.deg),CRPIX1=cx+1,CRPIX2=cy+1,
            CD1_1=float(cd[0,0]),CD1_2=float(cd[0,1]),CD2_1=float(cd[1,0]),CD2_2=float(cd[1,1]))
    anchor=dict(session_id=s,mono_before_ns='999900000',mono_after_ns='1000100000',utc_ns=str(utc_sec*NS),
                utc_uncertainty_ns='1000000')
    clock=dict(schema_version=1,session_id=s,clock='elapsedRealtimeNanos',utc_scale='UTC_POSIX',rate_bound_ppm=30,anchors=[anchor])
    data=dict(schema_version=1,source_kind='synthetic_wcs',pixel_layout='raw_x_right_y_down',width_px=w,height_px=h,
            optical_center_xy_zero_based=[cx,cy],wcs_header=hd,site=dict(latitude_deg=lat,longitude_deg_east=lon,height_m=height),
            clock_record=clock,event=dict(session_id=s,mono_ns=str(NS),event_uncertainty_ns='1000000'))
    if case=='wrong_layout':data['pixel_layout']='unknown'
    if case=='wrong_frame':hd['RADESYS']='FK5'
    if case=='missing_clock':clock['rate_bound_ppm']=None
    return data,enu(center.az.deg,center.alt.deg),f

CASES=('normal','mirror','shear','low_altitude','wrong_layout','wrong_frame','missing_clock')
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path)
    p.add_argument('--output',type=Path,default=Path('results/M2-07.json'))
    a=p.parse_args()
    if a.input:print(json.dumps(adapt(json.loads(a.input.read_text())),indent=2));return
    rows=[]
    for case,seed in itertools.product(CASES,range(24)):
        data,truth,focal=synthetic_header(case,seed)
        r=adapt(data)
        err=None
        if r['status']=='pose_candidate':
            from .pose_record import quat
            z=quat(r['reference']['quaternion_wxyz']).as_matrix()[:,2]
            err=float(np.degrees(np.arctan2(np.linalg.norm(np.cross(z,truth)),z@truth)))
        rows.append(dict(case=case,seed=seed,focal_mm=focal,status=r['status'],reason=r.get('reason',''),center_error_deg=err,step_difference_deg=r.get('step_difference_deg'),certificate_status=r.get('certificate_status')))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows),'synthetic WCS records')
if __name__=='__main__':main()
