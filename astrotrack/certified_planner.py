"""M2-27 conditional measurement-to-budget adapter, offline only.
Certificates are declarations needing independent verification. No device control.
"""
import math
import numpy as np
from .model import OMEGA,geometry
from .pose_record import quat
from .pose_fusion import fuse
from .wcs_pose import adapt
from .exposure_sync import exposure_sync
from .rigid_limit import roi_grid,minimax,sensor_coordinates
from .zenith_budget import project
from .joint_budget import support,BUDGET

def finite(value,lo,hi,name):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or not lo<=value<=hi:
        raise ValueError(name)
    return float(value)

def projected_perturbation(focal,roi,seconds,pose_deg,latitude_deg_error,focal_fraction):
    """Uniform per-point displacement difference, over nominal ROI and time.
    Not bounds on distortion or actual optical hardware.
    """
    _,_,f=geometry(focal);pmax=math.hypot(3000*roi,2000*roi)
    fm=f*(1-focal_fraction);fp=f*(1+focal_fraction)
    th=OMEGA*seconds/2
    phi=math.atan(pmax/fm)+th
    if phi>=math.pi/2:raise ValueError('nonforward_bound')
    d_axis=2*math.sin(math.radians(min(180.,pose_deg+latitude_deg_error))/2)
    d_rot=(abs(math.sin(th))+2*abs(1-math.cos(th)))*d_axis
    angular=fp*d_rot/math.cos(phi)**2
    # Derivative of projected displacement D(f)=N(f)/Z(f), where x is
    # fixed pixel vector and R is a rotation over |theta|<=th.
    k=2*math.sin(th/2);z=1-k*math.sqrt(1+(pmax/fm)**2)
    if z<=0:raise ValueError('nonforward_scale_bound')
    n=k*(2*pmax+fp+pmax*pmax/fm)
    np_=k*(1+pmax*pmax/fm**2)
    zp=k*pmax/fm**2
    scale=f*focal_fraction*(np_/z+n*zp/z**2)
    speed=fp*OMEGA/math.cos(phi)**2
    radius=fp*math.tan(phi)
    return dict(pose_displacement_px=angular,focal_displacement_px=scale,star_speed_px_s=speed,ray_radius_px=radius)

def nominal(focal,roi,seconds,r,latitude,dt=.05,ncheck=12):
    p=roi_grid(focal,roi,9);v=roi_grid(focal,roi,ncheck)
    nodes=np.array([-seconds/2,0.,seconds/2]);q=project(p,nodes,r,focal,latitude)
    fits=[minimax(p,x) for x in q]
    tr=np.stack([x[0] for x in fits]);a=np.unwrap([x[1] for x in fits])
    t=np.linspace(nodes[0],nodes[-1],2*math.ceil(seconds/2/dt)+1)
    tt=np.stack([np.interp(t,nodes,tr[:,j]) for j in (0,1)],axis=-1)
    aa=np.interp(t,nodes,a)
    xy=sensor_coordinates(project(v,t,r,focal,latitude),tt,aa)
    _,hi=support(xy-v)
    tr_speed=float(np.max(np.linalg.norm(np.diff(tr,axis=0),axis=1))/(seconds/2))
    roll_speed=float(np.max(abs(np.diff(a)))/(seconds/2))
    trmax=float(np.max(np.linalg.norm(tr,axis=1)))
    return dict(sampled_geometry_px=float(max(hi)),dt_s=float(max(np.diff(t))),translation_speed_px_s=tr_speed,
                rotation_speed_rad_s=roll_speed,translation_radius_px=trmax)

def validate_record(c,kind,session,frame):
    if not isinstance(c,dict) or c.get('session_id')!=session or c.get('frame_sha256')!=frame:
        raise ValueError(kind+'_binding')
    if c.get('scope')!=kind or not isinstance(c.get('provenance'),str) or not c['provenance'].strip():
        raise ValueError(kind+'_certificate')
    if c.get('independently_bounded') is not True:raise ValueError(kind+'_unbounded')
    return c

def plan_record(bundle,*,dt=.05):
    """Evaluate one recorded same-frame timing/pose configuration.
    This is not permission to extrapolate a timing certificate to a longer future exposure.
    """
    try:
        if bundle.get('schema_version')!=1:raise ValueError('schema')
        exposure=bundle['exposure_bundle'];frame=exposure['frame_sha256'];sid=exposure['clock_record']['session_id']
        timing=exposure_sync(exposure)
        if timing['status']!='conditional_timing':return dict(status='unavailable',reason='timing_'+timing['reason'],actual_camera_verified=False)
        record=bundle['wcs_input']
        if record.get('frame_sha256')!=frame or record.get('event')!=timing['midpoint_event'] or record.get('clock_record')!=exposure['clock_record']:
            raise ValueError('wcs_frame_event_or_clock_binding')
        w=adapt(record)
        if w['status']!='pose_candidate':return dict(status='unavailable',reason='wcs_'+w.get('reason','unavailable'),actual_camera_verified=False)
        ref=w['reference'];b=ref.get('orientation_uncertainty_deg')
        if b is None:raise ValueError('uncertified_wcs')
        if bundle.get('midpoint_reference_condition')!='independently_bounded' or not bundle.get('midpoint_reference_provenance'):
            raise ValueError('integrated_image_midpoint_not_certified')
        event=timing['midpoint_event'];target=int(event['mono_ns'])
        rate=finite(bundle['angular_rate_bound_deg_s'],0,1000,'angular_rate')
        # Conversion of a real WCS candidate may include combined epoch error;
        # adding event radius again is conservative, not falsely independent.
        star=dict(session_id=sid,sample_ns=target,time_radius_ns=int(event['event_uncertainty_ns']),calibration_valid=True,
                  frame='camera_to_enu_true',quaternion_wxyz=ref['quaternion_wxyz'],bound_deg=b,independent_reference=True)
        fused=fuse(session_id=sid,target_ns=target,angular_rate_bound_deg_s=rate,star=star,
                   phone=bundle.get('phone'),gravity=bundle.get('gravity'))
        if fused['status']!='conditional_pose':return dict(status='unavailable',reason='fusion_'+fused['status'],actual_camera_verified=False)
        c=validate_record(bundle['optical_certificate'],'focal_site',sid,frame)
        e=validate_record(bundle['execution_certificate'],'sensor_coordinate_error_and_lag_all_rows',sid,frame)
        sec=int(timing['target_duration_ns'])/1e9;focal=finite(exposure['focal_mm'],14,500,'focal')
        roi=finite(bundle['roi_fraction'],.1,1.,'roi');lat=finite(record['site']['latitude_deg'],-90,90,'latitude')
        frac=finite(c['focal_fraction'],0,.1,'focal_fraction');site=finite(c['latitude_error_deg'],0,10,'site_error')
        spatial=finite(c['unmodeled_spatial_error_px'],0,100,'spatial_error')
        if c.get('pixel_geometry_confirmed') is not True or (record['width_px'],record['height_px'])!=(6000,4000):
            raise ValueError('pixel_geometry_not_confirmed')
        # Check local WCS angular pixel scale against the independently
        # declared focal calibration. Refuse mismatched/binned pixel layouts.
        from astropy.wcs import WCS
        from astropy.io.fits import Header
        wc=WCS(Header(record['wcs_header']))
        cx,cy=record['optical_center_xy_zero_based']
        x=wc.pixel_to_world([cx,cx+1,cx],[cy,cy,cy+1])
        scales=[float(x[0].separation(y).degree) for y in x[1:]]
        expected=math.degrees(math.atan(1/geometry(focal)[2]))
        wcs_frac=finite(c['wcs_scale_fraction'],0,.1,'wcs_scale_fraction')
        if any(abs(v/expected-1)>frac/(1-frac)+wcs_frac+1e-6 for v in scales):
            raise ValueError('wcs_focal_scale_disagreement')
        # M2-23 may select a tighter independently bounded prior; its error
        # remains conditional, without averaging dependent sources.
        pdeg=finite(fused['bound_deg'],0,180,'pose_bound')
        lag=finite(e['control_time_error_s'],0,1,'control_lag')
        err=finite(e['position_error_px'],0,100,'execution_error')
        edge=(int(timing['maximum_duration_deviation_ns'])/2+int(timing['midpoint_utc']['utc_radius_ns']))/1e9
        q=quat(fused['quaternion_wxyz']);a=projected_perturbation(focal,roi,sec+2*edge,pdeg,site,frac)
        nominal_result=nominal(focal,roi,sec,q,lat,dt)
        vctrl=nominal_result['translation_speed_px_s']+nominal_result['rotation_speed_rad_s']*(a['ray_radius_px']+nominal_result['translation_radius_px'])
        # Every ROI ray: nearest time sample is at most dt/2 away. Diameter
        # enclosure grows by L*dt for the two endpoints of a trail.
        time_grid=(a['star_speed_px_s']+vctrl)*nominal_result['dt_s']
        geometry_px=nominal_result['sampled_geometry_px']+time_grid
        pose_optics=2*(a['pose_displacement_px']+a['focal_displacement_px'])
        timing_px=2*((a['star_speed_px_s']+vctrl)*edge+vctrl*lag)
        execution_px=2*err
        model=geometry_px+pose_optics+2*spatial;total=model+timing_px+execution_px
        blockers=[k for k,v,l in zip(('model','timing','execution','joint'),(model,timing_px,execution_px,total),(*BUDGET,1.)) if v>l]
        return dict(status='conditional_pass' if not blockers else 'conditional_reject',reason='',blockers=blockers,
          focal_mm=focal,seconds=sec,roi_fraction=roi,selected_source=fused['selected'],pose_bound_deg=pdeg,edge_bound_s=edge,
          sampled_geometry_px=nominal_result['sampled_geometry_px'],time_grid_margin_px=time_grid,
          model_px=model,pose_optics_px=pose_optics,unmodeled_spatial_px=2*spatial,timing_px=timing_px,execution_px=execution_px,joint_px=total,
          range_status='unknown',scope='sampled_spatial_stars_conditional_continuous_time',actual_camera_verified=False,real_camera_maximum_s=None)
    except (KeyError,TypeError,ValueError,AttributeError,OverflowError) as e:
        return dict(status='unavailable',reason=str(e)[:160],actual_camera_verified=False)

def main():
    import argparse,json
    from pathlib import Path
    p=argparse.ArgumentParser(description='Conditional offline same-exposure planning evidence review')
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path)
    p.add_argument('--dt',type=float,default=.025)
    a=p.parse_args()
    if not .005<=a.dt<=.25:p.error('dt must be between .005 and .25 seconds')
    out=json.dumps(plan_record(json.loads(a.input.read_text()),dt=a.dt),indent=2,allow_nan=False)+'\n'
    if a.output:a.output.write_text(out)
    else:print(out,end='')
if __name__=='__main__':main()
