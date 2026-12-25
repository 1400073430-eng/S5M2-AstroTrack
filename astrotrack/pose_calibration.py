"""Offline synthetic phone-to-camera orientation calibration.
No phone, camera, actual coordinates or device communication.
"""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from .model import OMEGA,geometry
from .optimize import grid

LATITUDE_DEG=35.  # arbitrary synthetic latitude, not collected location

def camera_to_enu(az,alt,roll):
    a,h,r=np.radians([az,alt,roll])
    z=np.array([np.sin(a)*np.cos(h),np.cos(a)*np.cos(h),np.sin(h)])
    x=np.array([np.cos(a),-np.sin(a),0.])
    y=np.cross(z,x)
    return np.column_stack((x,y,z))@Rotation.from_rotvec([0.,0.,r]).as_matrix()

def angle_deg(a,b):
    return np.degrees(Rotation.from_matrix(np.swapaxes(a,-1,-2)@b).magnitude())

def mean_rotation(r):
    u,_,vt=np.linalg.svd(np.mean(r,axis=0))
    d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt)
    return u@d@vt

def calibrate(phone,reference,robust=True):
    # Phone->ENU P; Camera->ENU C; fixed Camera->Phone M = P^T C.
    rel=np.swapaxes(phone,-1,-2)@reference
    if robust:
        distances=np.array([angle_deg(a,rel) for a in rel])
        medoid=rel[np.argmin(np.median(distances,axis=1))]
        keep=angle_deg(medoid,rel)<=.6
    else:keep=np.ones(len(rel),bool)
    if keep.sum()<6:return None,keep
    m=mean_rotation(rel[keep])
    return m,keep

def diversity(reference,keep):
    d=reference[keep,:,2]
    if len(d)<6:return False
    sep=np.degrees(np.arccos(np.clip(d@d.T,-1,1))).max()
    alt=np.degrees(np.arcsin(np.clip(d[:,2],-1,1)))
    return bool(sep>=60 and np.ptp(alt)>=20)

def field_motion(c,p,focal,duration=60,latitude_deg=LATITUDE_DEG):
    # Spin of the local celestial sphere about the Earth axis. We compare
    # projected *displacement*, not absolute pointing alignment.
    a=np.radians(latitude_deg)
    earth=np.array([0.,np.cos(a),np.sin(a)])
    axis=c.T@earth
    _,_,f=geometry(focal)
    ray=np.column_stack((p/f,np.ones(len(p))))
    v=Rotation.from_rotvec(-OMEGA*duration*axis).apply(ray)
    return f*v[:,:2]/v[:,2,None]-p

def error_px(a,b,focal,latitude_deg=LATITUDE_DEG):
    p,roi,_=grid(focal,False,17);p=p[roi]
    return float(np.linalg.norm(field_motion(a,p,focal,latitude_deg=latitude_deg)-field_motion(b,p,focal,latitude_deg=latitude_deg),axis=1).max())

def small_noise(rng,n,sigma):
    return Rotation.from_rotvec(np.radians(rng.normal(0,sigma,(n,3)))).as_matrix()

def generate(case,ntrain,seed):
    rng=np.random.default_rng(seed); ntest=ntrain//2;n=ntrain+ntest
    mount=Rotation.from_euler('xyz',[3.,-2.,12.],degrees=True).as_matrix()
    az=rng.uniform(0,360,n);alt=rng.uniform(20,80,n);roll=rng.uniform(-90,90,n)
    if case=='cluster':
        az[:ntrain]=100+rng.uniform(-2,2,ntrain);alt[:ntrain]=40+rng.uniform(-2,2,ntrain)
        roll[:ntrain]=rng.uniform(-2,2,ntrain)
    c=np.array([camera_to_enu(a,h,r) for a,h,r in zip(az,alt,roll)])
    p=c@mount.T@small_noise(rng,n,.08)
    c_ref=c@small_noise(rng,n,.03)
    yaw=np.zeros(n)
    if case=='train_outliers':
        ix=rng.choice(ntrain,max(1,ntrain//4),replace=False);yaw[ix]=rng.choice([-3.,3.],len(ix))
    if case=='holdout_shift':yaw[ntrain:]=1.5
    if case=='permanent_yaw':yaw[:]=1.5
    p=Rotation.from_rotvec(np.column_stack((np.zeros(n),np.zeros(n),np.radians(yaw)))).as_matrix()@p
    return c,p,c_ref,mount

def analyze(case,ntrain,seed):
    truth,p,ref,mount=generate(case,ntrain,seed)
    rows=[]
    for method in ('uncalibrated','mean','robust'):
        if method=='uncalibrated':m=np.eye(3);keep=np.ones(ntrain,bool)
        else:m,keep=calibrate(p[:ntrain],ref[:ntrain],method=='robust')
        covered=diversity(ref[:ntrain],keep)
        for focal in (24,500):
            row=dict(case=case,ntrain=ntrain,ntest=len(p)-ntrain,seed=seed,method=method,focal_mm=focal,
                     calibrated_count=int(keep.sum()),diversity_pass=covered)
            if m is None:
                rows.append(dict(row,mount_error_deg=None,holdout_pose_p95_deg=None,holdout_ref_max_px=None,
                                 holdout_true_max_px=None,gate='unavailable',true_pass=None));continue
            pred=p[ntrain:]@m
            measured=np.array([error_px(a,b,focal) for a,b in zip(pred,ref[ntrain:])])
            actual=np.array([error_px(a,b,focal) for a,b in zip(pred,truth[ntrain:])])
            # Independent holdout screen, strictly separated from calibration;
            # sample endpoint prediction budget only, not full G1.
            gate='pass' if covered and measured.max()<=.5 else 'reject'
            rows.append(dict(row,mount_error_deg=float(angle_deg(m,mount)),
                             holdout_pose_p95_deg=float(np.percentile(angle_deg(pred,truth[ntrain:]),95)),
                             holdout_ref_max_px=float(measured.max()),holdout_true_max_px=float(actual.max()),
                             gate=gate,true_pass=bool(actual.max()<=.5)))
    return rows

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,default=Path('results/M2-01.json'))
    a=p.parse_args()
    rows=[r for args in itertools.product(('clean','train_outliers','holdout_shift','permanent_yaw','cluster'),(6,12),range(20)) for r in analyze(*args)]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows),'method/focal runs;',len(rows)//6,'datasets')
if __name__=='__main__':main()
