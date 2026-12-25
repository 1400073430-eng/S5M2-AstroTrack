"""M2-33 same-catalog offline chain, never camera commands or hardware verification."""
import hashlib, math
import numpy as np
from scipy.spatial.transform import Rotation
from .blind_solve import project_catalog,render,detect,solve_local,refine_pinhole
from .deep_plate import decode_tycho_index
from .pose_fusion import fuse,distance,UP
from .pose_record import quat,wxyz
from .wcs_pose import adapt
from .certified_planner import nominal,projected_perturbation
from .rigid_limit import roi_grid,minimax,sensor_coordinates
from .zenith_budget import project
from .joint_budget import support
from .stack_planner import optimize
from .optimized_planner import LIMITS
from .sequence_stack import process_sequence

SHAPE=(400,600);LAT=35.;T=10**9

def preflight(flags):
    required=('tripod_fixed','ordinary_ibis_off','lens_ois_off','mode_exclusive','offline_only')
    failed=[k for k in required if flags.get(k) is not True]
    return dict(status='blocked' if failed else 'simulation_only',missing=failed,actual_camera_verified=False)
def digest(a):return hashlib.sha256(np.asarray(a,dtype='<f4').tobytes()).hexdigest()
def exact_wcs(ra,dec,focal,roll):
    from astropy.wcs import WCS
    a,d,r=np.radians([ra,dec,roll]);z=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
    x=np.array([np.sin(a),-np.cos(a),0.]);y=np.cross(z,x);x,y=np.cos(r)*x+np.sin(r)*y,-np.sin(r)*x+np.cos(r)*y
    east=np.array([-np.sin(a),np.cos(a),0]);north=np.array([-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)])
    w=WCS(naxis=2);w.wcs.crpix=[600.5,400.5];w.wcs.crval=[ra,dec];w.wcs.radesys='FK5';w.wcs.equinox=2000.;w.wcs.ctype=['RA---TAN','DEC--TAN']
    w.wcs.cd=np.degrees(np.array([[east@x,east@y],[north@x,north@y]])/(focal*1200/35.6))
    return w

def catalog_scene(index,ra,dec,focal,seed):
    xyz,mag=decode_tycho_index(index)
    a,d=np.radians([ra,dec]);axis=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
    radius=55 if focal<50 else 12
    keep=(xyz@axis>=np.cos(np.radians(radius)))&np.isfinite(mag)&(mag<= (6.5 if focal<50 else 10.5))&(mag>-5)
    v=xyz[keep];m=mag[keep];r=np.degrees(np.arctan2(v[:,1],v[:,0]))%360;dd=np.degrees(np.arctan2(v[:,2],np.hypot(v[:,0],v[:,1])))
    xy,g=project_catalog(r,dd,ra,dec,15,focal);xy=xy[g];m=m[g]
    # Choose bright stars in catalogue order with adequate separation for
    # the 600px rendering; no reference position is given to the solver.
    order=np.argsort(m);chosen=[]
    for i in order:
        if np.all(np.linalg.norm(xy[i]-xy[chosen],axis=1)>12) if chosen else True:chosen.append(i)
        if len(chosen)>=160:break
    xy=xy[chosen];m=m[chosen]
    preview=render(xy,m,seed,stellar_mag_reference=6. if focal<50 else 10.)
    return dict(preview=preview,xy=xy,mag=m,truth=exact_wcs(ra,dec,focal,15),focal=focal,ra=ra,dec=dec)

def blind(scene,files):
    import astrometry
    pts=detect(scene['preview'])
    if len(pts)<10:return dict(status='blocked',reason='insufficient_stars')
    try:
        with astrometry.Solver(files) as solver:
            m,status=solve_local(solver,pts,scene['focal'])
    except (TypeError,ValueError,RuntimeError) as e:return dict(status='blocked',reason='solver_'+str(e)[:100])
    if m is None:return dict(status='blocked',reason=status)
    w,n=refine_pinhole(m,pts)
    if n<10:return dict(status='blocked',reason='pinhole_refit_insufficient')
    return dict(status='candidate',wcs=w,stars=len(pts),matched=n,frame_sha256=digest(scene['preview']))

def wcs_record(w,scene,sid):
    from astropy.coordinates import SkyCoord,AltAz,EarthLocation
    from astropy.time import Time
    from astropy.utils import iers
    from astropy import units as u
    # Choose a simulated historical transit near the centre; not user location.
    times=1735689600+np.arange(24)*3600
    loc=EarthLocation.from_geodetic(0*u.deg,LAT*u.deg,50*u.m)
    with iers.conf.set_temp('auto_download',False):
        c=SkyCoord(scene['ra']*u.deg,scene['dec']*u.deg,frame='fk5',equinox='J2000')
        alt=c.transform_to(AltAz(obstime=Time(times,format='unix'),location=loc,pressure=0*u.hPa)).alt.deg
    utc=int(times[np.argmax(alt)])*T
    clock=dict(schema_version=1,session_id=sid,clock='elapsedRealtimeNanos',utc_scale='UTC_POSIX',rate_bound_ppm=30,
      anchors=[dict(session_id=sid,mono_before_ns=str(T-100000),mono_after_ns=str(T+100000),utc_ns=str(utc),utc_uncertainty_ns='1000000')])
    return dict(schema_version=1,source_kind='synthetic_wcs',pixel_layout='raw_x_right_y_down',width_px=1200,height_px=800,
       optical_center_xy_zero_based=[599.5,399.5],wcs_header=dict(w.to_header().items()),site=dict(latitude_deg=LAT,longitude_deg_east=0.,height_m=50.),
       clock_record=clock,event=dict(session_id=sid,mono_ns=str(T),event_uncertainty_ns='1000000'),
       combined_orientation_certificate=dict(covers=['solution','optical_center','site','epoch','atmosphere','transform'],provenance='fixed synthetic orientation bound (verified after solve)',bound_deg=.04))

def pose_stage(scene,candidate,fault=None):
    sid='synthetic-chain';rec=wcs_record(candidate['wcs'],scene,sid)
    if fault=='missing_wcs_bound':del rec['combined_orientation_certificate']
    out=adapt(rec)
    if out['status']!='pose_candidate' or out['reference']['orientation_uncertainty_deg'] is None:return dict(status='blocked',reason='wcs_missing_or_invalid')
    # Independent simulation truth, not used by the blind solver.
    tr=adapt(wcs_record(scene['truth'],scene,sid))
    if tr['status']!='pose_candidate':return dict(status='blocked',reason='invalid_truth_fixture')
    truth=quat(tr['reference']['quaternion_wxyz']);s=quat(out['reference']['quaternion_wxyz'])
    if distance(s,truth)>.04:return dict(status='blocked',reason='synthetic_reference_bound_exceeded')
    p=Rotation.from_euler('z',5 if fault=='pose_conflict' else .15,degrees=True)*truth
    one=dict(session_id=sid,sample_ns=T,time_radius_ns=1000000,calibration_valid=True)
    phone=dict(one,frame='camera_to_enu_true',quaternion_wxyz=wxyz(p),bound_deg=.3)
    g=dict(one,frame='camera_optical_up',static_valid=True,vector=truth.inv().apply(UP).tolist(),bound_deg=.1)
    star=dict(one,frame='camera_to_enu_true',quaternion_wxyz=wxyz(s),bound_deg=.04,independent_reference=True)
    if fault=='stale_phone':phone['sample_ns']=T-500000000
    z=fuse(session_id=sid,target_ns=T,angular_rate_bound_deg_s=.1,phone=phone,gravity=g,star=star)
    if z['status']!='conditional_pose':return dict(status='blocked',reason='fusion_'+z['status'])
    return dict(status='conditional',truth=truth,estimated=quat(z['quaternion_wxyz']),bound=z['bound_deg'],source=z['selected'],
       truth_error_deg=distance(quat(z['quaternion_wxyz']),truth),rejected=z['rejected'],wcs_center_deg=candidate['wcs'].wcs.crval.tolist())

def exposure_stage(scene,p,fault=None):
    # Planning uses the fused estimated pose only. Ground truth is not used.
    # Explicit synthetic future calibration assumptions, not same-frame timing
    # witnesses or measured hardware execution.
    f=scene['focal'];r=p['estimated'];rows=[]
    for sec in (1,2,5,10,15):
        a=projected_perturbation(f,1.,sec,p['bound'],.0001,.0001)
        n=nominal(f,1.,sec,r,LAT,dt=.01,ncheck=12)
        speed=n['translation_speed_px_s']+n['rotation_speed_rad_s']*(a['ray_radius_px']+n['translation_radius_px'])
        geom=n['sampled_geometry_px']+(a['star_speed_px_s']+speed)*n['dt_s']
        optical=geom+2*(a['pose_displacement_px']+a['focal_displacement_px'])
        timing=2*((a['star_speed_px_s']+speed)*.001+speed*.001)
        execution=2*(1. if fault=='no_exposure' else .01)
        total=optical+timing+execution
        rows.append(dict(seconds=sec,roi=1.,model_px=optical,timing_px=timing,execution_px=execution,joint_px=total,
                         strict_pass=all(v<=LIMITS[k] for k,v in zip(LIMITS,(optical,timing,execution,total)))))
    plan=optimize(rows,wall_s=120,shutter='efc',trigger='timelapse',gap_s=1.,accept_probability=1.,storage_frames=6,roi_fraction=1.)
    choice=plan['longest_sharp_candidate']
    if choice is None:return dict(status='blocked',reason='no_qualified_exposure',rows=rows)
    return dict(status='conditional',selected_s=choice['seconds'],attempted=choice['attempted'],rows=rows,choice=choice)

def render_sequence(scene,p,plan,seed,fault=None):
    f=scene['focal'];sec=plan['selected_s'];true=p['truth'];est=p['estimated']
    # Same catalog as the blind-solve preview. Preview 1200x800 maps to
    # full sensor coordinate units by x5. Sequence 600x400 maps by /10.
    raw=(scene['xy']-np.array([599.5,399.5]))*5
    center=np.array([299.5,199.5]);train=roi_grid(f,1.,9)
    rng=np.random.default_rng(seed);flux=np.linspace(360.,120.,len(raw))
    frames=[];vars_=[];records=[];truth_pos=[];trails=[];sampled=[]
    # From estimated sky motion across the scheduled sequence, not truth.
    end_time=(plan['attempted']-1)*(sec+1.)
    prediction=project(train,np.array([0.,end_time]),est,f,LAT)
    max_shift=max(28.,float(np.max(abs(prediction[1]-prediction[0]))/10)+4.)
    if max_shift>.25*min(SHAPE):return dict(status='blocked',reason='predicted_search_radius_exceeds_model'),None
    for i in range(plan['attempted']):
        t0=i*(sec+1.);times=np.linspace(t0,t0+sec,9)
        q=project(raw,times,true,f,LAT)
        pred=project(train,np.array([t0,t0+sec/2,t0+sec]),est,f,LAT)
        fits=[minimax(pred[0],v) for v in pred]
        tr=np.stack([np.interp(times,[t0,t0+sec/2,t0+sec],[v[0][j] for v in fits]) for j in (0,1)],axis=-1)
        aa=np.interp(times,[t0,t0+sec/2,t0+sec],np.unwrap([v[1] for v in fits]))
        sensor=sensor_coordinates(q,tr,aa)
        if fault=='bad_frame' and i==3:sensor[:,:,0]+=np.linspace(-15,15,len(times))[:,None]
        trails.append(float(np.max(np.linalg.norm(sensor[-1]-sensor[0],axis=1))))
        _,width=support(sensor-sensor[0]);sampled.append(float(max(width)))
        xy=sensor/10+center
        truth_pos.append(xy.mean(axis=0))
        rate=np.full(SHAPE,2.,float)
        for z,amp in zip(xy.transpose(1,0,2),flux):
            xx,yy=z.mean(axis=0);x0=max(0,int(xx)-9);x1=min(SHAPE[1],int(xx)+10);y0=max(0,int(yy)-9);y1=min(SHAPE[0],int(yy)+10)
            if x0>=x1 or y0>=y1:continue
            Y,X=np.mgrid[y0:y1,x0:x1]
            for x,y in z:rate[y0:y1,x0:x1]+=amp/len(z)*np.exp(-((X-x)**2+(Y-y)**2)/(2*1.15**2))/(2*np.pi*1.15**2)
        e=rate*sec;im=rng.poisson(e).astype(np.float32)+rng.normal(0,3,SHAPE).astype(np.float32)
        start=int(round((t0+1)*T));end=start+int(round(sec*T))
        records.append(dict(session_id='synthetic-chain',frame_sha256=digest(im),start_ns=str(start),end_ns=str(end),start_radius_ns='1000000',end_radius_ns='1000000',time_source='synthetic_independent',independently_bounded=True,linear_calibrated=True,fixed_gain=True))
        frames.append(im);vars_.append(e+9.)
    if fault=='bad_digest':records[-1]['frame_sha256']='a'*64
    try:stack,m,r=process_sequence(frames,vars_,records,max_shift_px=max_shift)
    except ValueError as e:return dict(status='blocked',reason='stack_'+str(e)),None
    from .stacking import rot
    for row,positions in zip(r['rows'],truth_pos):
        if row['status']=='registered':
            mapped=(positions-center)@rot(row['rotation_rad']).T+np.array(row['translation_xy'])+center
            e=np.linalg.norm(mapped-truth_pos[0],axis=1)
            row['truth_registration_p95_px']=float(np.percentile(e,95))
    r['accepted_max_raw_sampled_trail_px']=max(sampled[row['index']] for row in r['rows'] if row['status']=='registered')
    r['catalog_digest']=hashlib.sha256(np.asarray(scene['xy'],dtype='<f8').tobytes()).hexdigest()
    r['max_raw_endpoint_trail_px']=max(trails);r['raw_endpoint_trails_px']=trails
    r['sampled_raw_trail_bound_px']=max(sampled);r['raw_sampled_trails_px']=sampled;r['predicted_registration_search_px']=max_shift
    r['minimum_accepted_met']=r['accepted']>=5
    r['synthetic_raw_trail_gate']=r['accepted_max_raw_sampled_trail_px']<=1.
    return dict(status='conditional_pass' if r['minimum_accepted_met'] and r['synthetic_raw_trail_gate'] else 'blocked',**r),(frames[0],stack,m['integration_s'])

def run_pipeline(scene,files,seed,flags,*,fault=None,cached_blind=None):
    """Sequential fail-closed orchestration. Only offline data paths exist."""
    row=dict(focal=scene['focal'],ra=scene['ra'],dec=scene['dec'],scenario=fault or 'normal')
    row['preflight']=preflight(flags)
    if row['preflight']['status']!='simulation_only':return row,None,None
    if cached_blind is not None and cached_blind.get('frame_sha256')==digest(scene['preview']):
        b=cached_blind
    else:b=blind(scene,files)
    row['blind']={k:v for k,v in b.items() if k!='wcs'}
    if b['status']!='candidate':return row,None,b
    q=pose_stage(scene,b,fault)
    row['pose']={k:v for k,v in q.items() if k not in ('truth','estimated')}
    if q['status']!='conditional':return row,None,b
    e=exposure_stage(scene,q,fault);row['exposure']=e
    if e['status']!='conditional':return row,None,b
    s,im=render_sequence(scene,q,e,seed,fault);row['stack']=s
    return row,im,b
