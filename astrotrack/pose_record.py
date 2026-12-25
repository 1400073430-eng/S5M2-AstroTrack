"""Read-only offline quaternion/timestamp/reference validation.
Reports conditional calibration-pair evidence, not camera control.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation,Slerp
from .time_bridge import bridge,ns,NS,ceil_rate
from .pose_calibration import angle_deg

MAX_GAP_NS=200_000_000

def quat(wxyz):
    q=np.asarray(wxyz,float)
    if q.shape!=(4,) or not np.isfinite(q).all() or abs(np.linalg.norm(q)-1)>1e-3:
        raise ValueError('invalid_unit_quaternion')
    return Rotation.from_quat(q[[1,2,3,0]])

def wxyz(r):
    q=r.as_quat()
    return q[[3,0,1,2]].tolist()

def bound_deg(x):
    if x is None:return None
    if not isinstance(x,(int,float)) or isinstance(x,bool) or not math.isfinite(x) or not 0<=x<=180:
        raise ValueError('invalid_angle_bound')
    return float(x)

def phone_rotation(s):
    if s.get('frame')!='phone_to_enu':raise ValueError('wrong_phone_frame')
    r=quat(s['quaternion_wxyz'])
    e=bound_deg(s.get('orientation_uncertainty_deg'))
    mode=s.get('north_mode')
    dc=s.get('declination_deg_east')
    de=s.get('declination_uncertainty_deg')
    if mode=='true_native':
        if dc is not None or de is not None:raise ValueError('conflicting_declination_metadata')
    elif mode in ('magnetic_uncorrected','true_already_corrected'):
        if not isinstance(dc,(int,float)) or isinstance(dc,bool) or not math.isfinite(dc) or abs(dc)>180:
            raise ValueError('invalid_declination')
        de=bound_deg(de)
        if mode=='magnetic_uncorrected':
            # East-positive magnetic declination rotates the magnetic ENU
            # frame clockwise about Up into true ENU. Apply exactly once.
            r=Rotation.from_rotvec([0.,0.,-np.radians(dc)])*r
        # Source orientation bound excludes this declared correction error.
        e=e+de if e is not None and de is not None else None
    else:raise ValueError('unknown_north_mode')
    return r,e

def validate_pair(bundle):
    try:
        if bundle.get('schema_version')!=1:return {'status':'invalid','reason':'schema'}
        clock=bundle['clock_record'];sid=clock['session_id'];ref=bundle['reference']
        if ref.get('session_id')!=sid:return {'status':'invalid','reason':'session_mismatch'}
        if ref.get('frame')!='camera_to_enu_true':return {'status':'invalid','reason':'wrong_reference_frame'}
        if ref.get('source_kind') not in ('independent_star_orientation','synthetic_independent_reference'):return {'status':'invalid','reason':'reference_source_not_declared'}
        target=ns(ref['mono_ns']);te=ns(ref['event_uncertainty_ns'])
        star=quat(ref['quaternion_wxyz']);se=bound_deg(ref.get('orientation_uncertainty_deg'))
        samples=bundle['pose_samples']
        if len(samples)<2:return {'status':'invalid','reason':'insufficient_samples'}
        times=[];errs=[];eps=[];rot=[];mode=None
        for s in samples:
            if s.get('session_id')!=sid:return {'status':'invalid','reason':'session_mismatch'}
            t=ns(s['mono_ns']);e=ns(s['event_uncertainty_ns'])
            if times and t<=times[-1]:return {'status':'invalid','reason':'nonincreasing_pose_timestamps'}
            r,b=phone_rotation(s)
            # A stream must declare one consistent north convention.
            if mode is not None and mode!=s['north_mode']:return {'status':'invalid','reason':'mixed_north_modes'}
            mode=s['north_mode'];times.append(t);eps.append(e);errs.append(b);rot.append(r)
        time_result=bridge(clock,dict(session_id=sid,mono_ns=ref['mono_ns'],event_uncertainty_ns=ref['event_uncertainty_ns']))
        if time_result['status']!='bounded':return {'status':'unavailable','reason':'utc_'+time_result['status']}
        if not times[0]<=target<=times[-1]:return {'status':'unavailable','reason':'outside_pose_samples'}
        j=min(int(np.searchsorted(times,target,side='right')),len(times)-1);i=j-1
        gap=times[j]-times[i]
        if gap>MAX_GAP_NS:return {'status':'unavailable','reason':'pose_gap'}
        if errs[i] is None or errs[j] is None or se is None:return {'status':'unavailable','reason':'missing_orientation_certificate'}
        rate=bundle.get('angular_rate_bound_deg_s')
        if rate is None:return {'status':'unavailable','reason':'missing_rate_certificate'}
        if not isinstance(rate,(int,float)) or isinstance(rate,bool) or not math.isfinite(rate) or not 0<=rate<=1000:
            return {'status':'invalid','reason':'invalid_rate'}
        ppm=clock['rate_bound_ppm']
        def seconds_with_bound(d):return (d+ceil_rate(d,ppm))/NS
        maxstep=rate*seconds_with_bound(gap+eps[i]+eps[j])+errs[i]+errs[j]
        if angle_deg(rot[i].as_matrix(),rot[j].as_matrix())>maxstep+1e-9:
            return {'status':'inconsistent','reason':'angular_rate_disagreement'}
        fraction=(target-times[i])/gap
        estimate=Slerp([0.,1.],Rotation.from_quat(np.stack((rot[i].as_quat(),rot[j].as_quat()))))([fraction])[0]
        # Bound interpolation relative to either independently certified endpoint.
        b=min(errs[k]+rate*seconds_with_bound(abs(target-times[k])+eps[k]+te)+float(angle_deg(rot[k].as_matrix(),estimate.as_matrix())) for k in (i,j))
        mount=estimate.inv()*star
        return {'status':'bounded_pair','phone_quaternion_wxyz':wxyz(estimate),
                'mount_quaternion_wxyz':wxyz(mount),'phone_bound_deg':float(b),
                'pair_bound_deg':float(b+se),'utc_radius_ns':time_result['utc_radius_ns'],
                'gap_ns':str(gap),'north_mode':mode,'actual_camera_verified':False}
    except (ValueError,TypeError,KeyError,IndexError,AttributeError) as e:
        return {'status':'invalid','reason':str(e)[:120]}

def random_rot(rng,e):
    axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
    return Rotation.from_rotvec(axis*np.radians(rng.uniform(0,e)))

def synthetic(case,seed):
    rng=np.random.default_rng(seed)
    sid='synthetic-pose-session'
    mount=Rotation.from_euler('xyz',[3,-2,12],degrees=True)
    base=Rotation.from_euler('xyz',[10,20,30],degrees=True)
    def p(t):return Rotation.from_rotvec([0,0,np.radians(.5*(t/NS-1))])*base
    mode='magnetic_uncorrected' if case in ('magnetic','false_declination') else 'true_already_corrected' if case=='already_corrected' else 'true_native'
    samples=[]
    tarr=(NS,NS+100_000_000) if case!='gap' else (NS,NS+500_000_000)
    for k,t in enumerate(tarr):
        actual=t+int(rng.integers(-1_000_000,1_000_001))
        r=p(actual)*random_rot(rng,.02)
        s=dict(session_id=sid,frame='phone_to_enu',north_mode=mode,mono_ns=str(t),event_uncertainty_ns='1000000',orientation_uncertainty_deg=.02)
        if mode!='true_native':
            s.update(declination_deg_east=7.02,declination_uncertainty_deg=.03)
        if mode=='magnetic_uncorrected':
            r=Rotation.from_rotvec([0,0,np.radians(27 if case=='false_declination' else 7)])*r
        s['quaternion_wxyz']=wxyz(r)
        if k and case=='sign_flip':s['quaternion_wxyz']=[-v for v in s['quaternion_wxyz']]
        samples.append(s)
    target=NS+50_000_000
    actual_target=target+int(rng.integers(-1_000_000,1_000_001))
    star=p(actual_target)*mount*random_rot(rng,.01)
    ref=dict(session_id=sid,frame='camera_to_enu_true',source_kind='synthetic_independent_reference',mono_ns=str(target),event_uncertainty_ns='1000000',
             orientation_uncertainty_deg=.01,quaternion_wxyz=wxyz(star))
    source=1_800_000_000*NS
    anchors=[dict(session_id=sid,mono_before_ns=str(t-100_000),mono_after_ns=str(t+100_000),utc_ns=str(source+t),utc_uncertainty_ns='1000000') for t in (NS//2,2*NS)]
    clock=dict(schema_version=1,session_id=sid,clock='elapsedRealtimeNanos',utc_scale='UTC_POSIX',rate_bound_ppm=30,anchors=anchors)
    bundle=dict(schema_version=1,clock_record=clock,pose_samples=samples,reference=ref,angular_rate_bound_deg_s=.6)
    if case=='bad_quat':samples[0]['quaternion_wxyz']=[3,0,0,0]
    if case=='wrong_frame':samples[0]['frame']='enu_to_phone'
    if case=='duplicate_time':samples[1]['mono_ns']=samples[0]['mono_ns']
    if case=='wrong_session':ref['session_id']='other-synthetic-session'
    if case=='wrong_source':ref['source_kind']='phone_self_reference'
    if case=='unknown_pose':samples[0]['orientation_uncertainty_deg']=None
    if case=='unknown_reference':ref['orientation_uncertainty_deg']=None
    if case=='unknown_rate':bundle['angular_rate_bound_deg_s']=None
    if case=='conflicting_declination':samples[0]['declination_deg_east']=7.
    if case=='wall_jump':anchors[1]['utc_ns']=str(int(anchors[1]['utc_ns'])+NS)
    if case=='angular_jump':samples[1]['quaternion_wxyz']=wxyz(Rotation.from_euler('z',30,degrees=True)*p(tarr[1]))
    return bundle,mount

CASES=('true','magnetic','already_corrected','sign_flip','gap','bad_quat','wrong_frame','duplicate_time','wrong_session','wrong_source','unknown_pose','unknown_reference','unknown_rate','conflicting_declination','wall_jump','angular_jump','false_declination')

def simulate(case,seed):
    bundle,m=synthetic(case,seed)
    r=validate_pair(bundle)
    if r['status']=='bounded_pair':
        actual=float(angle_deg(quat(r['mount_quaternion_wxyz']).as_matrix(),m.as_matrix()))
        return dict(case=case,seed=seed,status=r['status'],reason='',bound_deg=r['pair_bound_deg'],true_error_deg=actual,covered=actual<=r['pair_bound_deg']+1e-9)
    return dict(case=case,seed=seed,status=r['status'],reason=r['reason'],bound_deg=None,true_error_deg=None,covered=None)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,default=Path('results/M2-04.json'))
    p.add_argument('--input',type=Path)
    a=p.parse_args()
    if a.input:
        print(json.dumps(validate_pair(json.loads(a.input.read_text())),indent=2));return
    rows=[simulate(*v) for v in itertools.product(CASES,range(40))]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows),'synthetic pose records')
if __name__=='__main__':main()
