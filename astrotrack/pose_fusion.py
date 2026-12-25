"""Offline conditional fusion of calibrated optical-frame gravity, heading and WCS.
No hardware I/O. A certificate is an input assumption, not a measured guarantee.
"""
import math
import numpy as np
from scipy.spatial.transform import Rotation
from .pose_record import quat, wxyz, bound_deg

UP=np.array([0.,0.,1.])
AXES={'x':np.array([1.,0.,0.]),'y':np.array([0.,1.,0.]),'z':UP}

def distance(a,b):
    return float(np.degrees((a.inv()*b).magnitude()))

def angular(a,b):
    return float(np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b)),np.dot(a,b))))

def align(a,b):
    axis=np.cross(a,b); s=np.linalg.norm(axis); c=np.dot(a,b)
    if s<1e-10:
        if c<0: raise ValueError('antipodal_gravity')
        return Rotation.identity()
    return Rotation.from_rotvec(axis/s*np.arctan2(s,c))

def azimuth(v):
    return float(np.degrees(np.arctan2(v[0],v[1])))

def wrap(d): return (d+180)%360-180

def heading_shift_bound(angle,h):
    # For a unit vector within an angular cap around the estimated vector,
    # a meridian tangent to the cap bounds the azimuth excursion.
    if angle>=90 or h<=np.sin(np.radians(angle))+1e-9: return None
    return float(np.degrees(np.arcsin(np.sin(np.radians(angle))/h)))

def time_bound(record, target, sid, rate):
    if record.get('session_id')!=sid: raise ValueError('session_mismatch')
    if record.get('calibration_valid') is not True: raise ValueError('uncalibrated')
    t=record.get('sample_ns'); u=record.get('time_radius_ns')
    if type(t) is not int or type(u) is not int or min(t,u)<0:
        raise ValueError('bad_time')
    gap=abs(t-target)+u
    if gap>200_000_000: raise ValueError('stale')
    b=bound_deg(record.get('bound_deg'))
    if b is None: raise ValueError('missing_bound')
    return min(180.,b+rate*gap/1e9)

def fuse(*, session_id, target_ns, angular_rate_bound_deg_s, phone=None, gravity=None, star=None):
    """All timestamps in a previously validated shared monotonic clock.
    Target is an exact nominal instant; caller accounts for target radius separately.
    phone optionally includes independent optical-axis TRUE heading certificate.
    gravity is a unit vector toward local Up in calibrated optical coordinates.
    star is independent calibrated camera->true ENU pose.
    """
    if not isinstance(session_id,str) or not session_id or type(target_ns) is not int or target_ns<0:
        raise ValueError('bad_target')
    rate=angular_rate_bound_deg_s
    if isinstance(rate,bool) or not isinstance(rate,(int,float)) or not math.isfinite(rate) or not 0<=rate<=1000:
        raise ValueError('bad_rate')
    rejected={}; candidates={}; g=None; gb=None; p=None; pb=None; heading=None
    for name,record in [('phone',phone),('gravity',gravity),('star',star)]:
        if record is None: continue
        try:
            b=time_bound(record,target_ns,session_id,rate)
            if name=='gravity':
                if record.get('frame')!='camera_optical_up' or record.get('static_valid') is not True:
                    raise ValueError('unverified_gravity_frame_or_motion')
                v=np.asarray(record['vector'],float)
                if v.shape!=(3,) or not np.isfinite(v).all() or abs(np.linalg.norm(v)-1)>1e-6:
                    raise ValueError('invalid_unit_gravity')
                g=v/np.linalg.norm(v); gb=b
            else:
                if record.get('frame')!='camera_to_enu_true': raise ValueError('wrong_frame')
                if name=='star' and record.get('independent_reference') is not True:
                    raise ValueError('not_independent_star')
                r=quat(record['quaternion_wxyz'])
                candidates[name]=(r,b)
                if name=='phone': p,pb=r,b
        except (ValueError,KeyError,TypeError,AttributeError) as e:
            rejected[name]=str(e)
    issues=[]
    for name,(r,b) in candidates.items():
        if g is not None and angular(r.apply(g),UP)>b+gb+1e-8:
            issues.append(name+'_gravity_conflict')
    if 'star' in candidates and p is not None:
        s,sb=candidates['star']
        if distance(s,p)>sb+pb+1e-8: issues.append('phone_star_conflict')
    if p is not None and g is not None and not issues:
        try:
            # Minimum rotation uses no new independent yaw information.
            corrected=align(p.apply(g),UP)*p
            bound=min(180.,pb+distance(p,corrected))
            h=phone.get('heading')
            if h is not None:
                try:
                    # Separate explicit heading error at the target, not assumed
                    # from phone attitude or from the camera horizontal gauge.
                    axis=AXES[h['optical_axis']]
                    if h.get('true_north') is not True or h.get('calibration_valid') is not True:
                        raise ValueError('uncertified_heading')
                    angle=float(h['azimuth_deg']); hb=bound_deg(h.get('bound_deg'))
                    if hb is None or not math.isfinite(angle):raise ValueError('bad_heading')
                    # Heading is already certified at target; no stale sample shortcut.
                    if h.get('target_ns')!=target_ns or h.get('session_id')!=session_id:
                        raise ValueError('heading_time_mismatch')
                    v=corrected.apply(axis); horizontal=np.linalg.norm(v[:2])
                    drift=heading_shift_bound(gb,horizontal)
                    if drift is None: raise ValueError('heading_near_vertical')
                    delta=wrap(angle-azimuth(v))
                    candidate=Rotation.from_rotvec([0,0,-np.radians(delta)])*corrected
                    # Aligning candidate Up to truth costs <= gb. That may shift
                    # heading by <= drift; remaining rotation is pure world yaw.
                    cert=min(180.,gb+hb+drift)
                    if distance(candidate,p)>cert+pb+1e-8:
                        issues.append('heading_phone_conflict')
                    if 'star' in candidates and distance(candidate,candidates['star'][0])>cert+candidates['star'][1]+1e-8:
                        issues.append('heading_star_conflict')
                    candidates['gravity_heading']=(candidate,cert)
                except (KeyError,ValueError,TypeError,AttributeError) as e:
                    rejected['heading']=str(e)
            candidates['gravity_phone']=(corrected,bound)
        except ValueError as e:
            rejected['gravity_phone']=str(e)
    out={'status':'unavailable','selected':None,'quaternion_wxyz':None,'bound_deg':None,
         'candidate_bounds_deg':{k:float(v[1]) for k,v in candidates.items()},
         'rejected':rejected,'conflicts':issues,'actual_camera_verified':False,
         'gravity_vector':g.tolist() if g is not None else None,'gravity_bound_deg':gb}
    if issues: out['status']='conflict';return out
    if candidates:
        k,(r,b)=min(candidates.items(),key=lambda kv:kv[1][1])
        out.update(status='conditional_pose',selected=k,quaternion_wxyz=wxyz(r),bound_deg=float(b))
    elif g is not None: out['status']='tilt_only'
    return out
