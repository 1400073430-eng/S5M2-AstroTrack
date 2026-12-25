"""Offline batch calibration from independent reference pairs with explicit bounds."""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from .pose_record import validate_pair,quat,wxyz,synthetic,random_rot
from .pose_calibration import angle_deg,mean_rotation,diversity,error_px,camera_to_enu
from .reference_bound import reference_bound

def calibrate_batch(data):
    """Training and holdout are disjoint. Never writes camera or phone state."""
    if data.get('schema_version')!=1 or not data.get('mount_session_id'):
        return {'status':'invalid','reason':'schema_or_mount_session'}
    lat=data.get('site_latitude_deg')
    if not isinstance(lat,(int,float)) or isinstance(lat,bool) or not math.isfinite(lat) or not -90<=lat<=90:
        return {'status':'invalid','reason':'explicit_site_latitude_required'}
    train=data.get('training',[]);hold=data.get('holdout',[])
    if len(train)<6 or len(hold)<3:return {'status':'unavailable','reason':'insufficient_train_or_holdout'}
    ids=set();keys=set()
    results=[]
    try:
        for group in (train,hold):
            part=[]
            for item in group:
                rid=item['reference_id'];bundle=item['bundle'];ref=bundle['reference']
                key=(ref['session_id'],ref['mono_ns'])
                if not isinstance(rid,str) or not rid or rid in ids or key in keys:
                    return {'status':'invalid','reason':'duplicate_reference_or_timestamp'}
                ids.add(rid);keys.add(key)
                if item['mount_session_id']!=data['mount_session_id']:
                    return {'status':'invalid','reason':'mount_session_mismatch'}
                r=validate_pair(bundle)
                if r['status']!='bounded_pair':
                    return {'status':'unavailable','reason':'pair_'+r['status'],'reference_id':rid}
                part.append((r,quat(ref['quaternion_wxyz']).as_matrix(),ref['orientation_uncertainty_deg']))
            results.append(part)
    except (AttributeError,TypeError,ValueError,KeyError):
        return {'status':'invalid','reason':'invalid_batch'}
    tr,ho=results
    # Independent reference field diversity; not a proof of full sky coverage.
    refs=np.array([c for _,c,_ in tr])
    if not diversity(refs,np.ones(len(tr),bool)):
        return {'status':'unavailable','reason':'insufficient_field_diversity'}
    mats=np.array([quat(r['mount_quaternion_wxyz']).as_matrix() for r,_,_ in tr])
    w=np.array([r['pair_bound_deg'] for r,_,_ in tr])
    # Pairwise geodesic inequality is necessary, not sufficient, for consistency.
    for i,a in enumerate(mats):
        if np.any(angle_deg(a,mats)>w[i]+w+1e-8):
            return {'status':'inconsistent','reason':'training_certificates_disagree'}
    est=mean_rotation(mats)
    radius=float(min(180,np.min(angle_deg(est,mats)+w)))
    # No holdout influences the fitted rotation or its training bound.
    checks=[]
    for r,c,se in ho:
        pair=quat(r['mount_quaternion_wxyz']).as_matrix()
        sep=float(angle_deg(est,pair))
        if sep>radius+r['pair_bound_deg']+1e-8:
            return {'status':'inconsistent','reason':'holdout_certificates_disagree'}
        pred=quat(r['phone_quaternion_wxyz']).as_matrix()@est
        checks.append((pred,c,se,r['phone_bound_deg']))
    focal_rows=[]
    for focal in (24,100,500):
        # Two independent conditional upper bounds: training mount + phone
        # at held-out pose, and observed optical difference + star reference.
        measured=max(error_px(p,c,focal,latitude_deg=lat) for p,c,_,_ in checks)
        train_hi=max(reference_bound(focal,60,min(180,radius+pe),0.) for _,_,_,pe in checks)
        ref_hi=max(error_px(p,c,focal,latitude_deg=lat)+reference_bound(focal,60,se,0.) for p,c,se,_ in checks)
        ref_lo=max(max(0.,error_px(p,c,focal,latitude_deg=lat)-reference_bound(focal,60,se,0.)) for p,c,se,_ in checks)
        hi=min(train_hi,ref_hi);lo=ref_lo
        if lo>hi+1e-8:return {'status':'inconsistent','reason':'optical_certificates_disagree'}
        focal_rows.append(dict(focal_mm=focal,observed_px=measured,lower_px=lo,upper_px=hi,
                               training_based_upper_px=train_hi,holdout_based_upper_px=ref_hi,
                               verdict='pass' if hi<=.5 else 'fail' if lo>.5 else 'uncertain'))
    return dict(status='conditional_calibration',mount_quaternion_wxyz=wxyz(Rotation.from_matrix(est)),
                training_bound_deg=radius,training_count=len(tr),holdout_count=len(ho),
                focal_results=focal_rows,actual_camera_verified=False)

def make_batch(case,seed,ntrain=6):
    rng=np.random.default_rng(seed);nhold=ntrain//2;mount_session='synthetic-mount'
    rows=[]
    for i in range(ntrain+nhold):
        b,m=synthetic('true',seed*100+i)
        # Every synthetic capture is a separate acquisition session, but one
        # declared unchanged mount. Make optical poses varied and independently held.
        sid=f'synthetic-pair-{i}'
        b['clock_record']['session_id']=sid
        for a in b['clock_record']['anchors']:a['session_id']=sid
        for s in b['pose_samples']:s['session_id']=sid
        b['reference']['session_id']=sid
        if case!='cluster':
            az=(i*360/max(ntrain,1)+rng.uniform(-5,5))%360
            alt=25+((i%3)*22)+rng.uniform(-2,2)
            target=Rotation.from_matrix(camera_to_enu(az,alt,rng.uniform(-90,90)))
            left=target*quat(b['reference']['quaternion_wxyz']).inv()
            for s in b['pose_samples']:s['quaternion_wxyz']=wxyz(left*quat(s['quaternion_wxyz']))
            b['reference']['quaternion_wxyz']=wxyz(left*quat(b['reference']['quaternion_wxyz']))
        if case=='low_precision':
            for s in b['pose_samples']:
                s['quaternion_wxyz']=wxyz(quat(s['quaternion_wxyz'])*random_rot(rng,.15))
                s['orientation_uncertainty_deg']+=.15
            b['reference']['quaternion_wxyz']=wxyz(quat(b['reference']['quaternion_wxyz'])*random_rot(rng,.08))
            b['reference']['orientation_uncertainty_deg']+=.08
        if (case=='training_conflict' and i==0) or (case=='holdout_conflict' and i==ntrain) or case=='common_false_certificate':
            b['reference']['quaternion_wxyz']=wxyz(quat(b['reference']['quaternion_wxyz'])*Rotation.from_euler('z',2,degrees=True))
        if case=='missing_certificate' and i==0:b['reference']['orientation_uncertainty_deg']=None
        rows.append(dict(reference_id=f'ref-{i}',mount_session_id=mount_session,bundle=b))
    data=dict(schema_version=1,mount_session_id=mount_session,site_latitude_deg=35.,training=rows[:ntrain],holdout=rows[ntrain:])
    if case=='duplicate':data['holdout'][0]=data['training'][0]
    if case=='remount':data['holdout'][0]['mount_session_id']='different-mount'
    return data,m

CASES=('normal','low_precision','cluster','training_conflict','holdout_conflict','missing_certificate','duplicate','remount','common_false_certificate')

def simulate(case,ntrain,seed):
    b,m=make_batch(case,seed,ntrain)
    r=calibrate_batch(b)
    base=dict(case=case,ntrain=ntrain,seed=seed,status=r['status'],reason=r.get('reason',''))
    if r['status']!='conditional_calibration':
        return [dict(base,focal_mm=f,training_bound_deg=None,true_mount_error_deg=None,mount_covered=None,
                     observed_px=None,upper_px=None,verdict='unavailable') for f in (24,100,500)]
    e=float(angle_deg(quat(r['mount_quaternion_wxyz']).as_matrix(),m.as_matrix()))
    return [dict(base,focal_mm=f['focal_mm'],training_bound_deg=r['training_bound_deg'],true_mount_error_deg=e,
                 mount_covered=e<=r['training_bound_deg']+1e-8,observed_px=f['observed_px'],
                 upper_px=f['upper_px'],verdict=f['verdict']) for f in r['focal_results']]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path)
    p.add_argument('--output',type=Path,default=Path('results/M2-06.json'))
    a=p.parse_args()
    if a.input:
        print(json.dumps(calibrate_batch(json.loads(a.input.read_text())),indent=2));return
    rows=[r for v in itertools.product(CASES,(6,12),range(20)) for r in simulate(*v)]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows)//3,'batches;',len(rows),'focal assessments')
if __name__=='__main__':main()
