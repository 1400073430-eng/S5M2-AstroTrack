"""Independent synthetic truth; no real camera telemetry or control."""
import json
import pathlib
import sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.pose_fusion import fuse, UP, azimuth, distance, AXES
from astrotrack.pose_record import wxyz,quat
from astrotrack.pose_calibration import camera_to_enu,error_px

T=10**9
def rcd(**kw):
    return dict(session_id='synthetic',sample_ns=T,time_radius_ns=0,calibration_valid=True,**kw)
def noise(rng,b):
    axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
    return Rotation.from_rotvec(axis*np.radians(rng.uniform(0,b)))
def pose(r,b,star=False):
    return rcd(frame='camera_to_enu_true',quaternion_wxyz=wxyz(r),bound_deg=b,independent_reference=star)
def run():
    rows=[]
    for seed in (611,947,1403):
        rng=np.random.default_rng(seed)
        for alt in (15,30,45,60,75,89.99):
            for i in range(16):
                truth=Rotation.from_matrix(camera_to_enu(rng.uniform(0,360),alt,rng.uniform(-180,180)))
                p=noise(rng,1.5)*truth
                g=noise(rng,.15).apply(truth.inv().apply(UP))
                s=noise(rng,.04)*truth
                phone=pose(p,1.5); gravity=rcd(frame='camera_optical_up',vector=g.tolist(),bound_deg=.15,static_valid=True)
                heading=dict(optical_axis='z',azimuth_deg=azimuth(truth.apply(UP))+rng.uniform(-.2,.2),bound_deg=.2,true_north=True,calibration_valid=True,target_ns=T,session_id='synthetic')
                hp=dict(phone,heading=heading)
                cases={'phone':dict(phone=phone),'phone_gravity':dict(phone=phone,gravity=gravity),'heading_gravity':dict(phone=hp,gravity=gravity),
                       'all':dict(phone=hp,gravity=gravity,star=pose(s,.04,True))}
                for mode,kw in cases.items():
                    o=fuse(session_id='synthetic',target_ns=T,angular_rate_bound_deg_s=0.,**kw)
                    assert o['status']=='conditional_pose',o
                    pred=quat(o['quaternion_wxyz']); err=distance(pred,truth)
                    rows.append(dict(seed=seed,alt=alt,trial=i,mode=mode,selected=o['selected'],bound_deg=o['bound_deg'],actual_deg=err,covered=err<=o['bound_deg']+1e-8,
                                     px24=error_px(pred.as_matrix(),truth.as_matrix(),24),px500=error_px(pred.as_matrix(),truth.as_matrix(),500)))
    summary={}
    for mode in ('phone','phone_gravity','heading_gravity','all'):
        a=[r for r in rows if r['mode']==mode]
        summary[mode]=dict(n=len(a),covered=sum(r['covered'] for r in a),selected={k:sum(r['selected']==k for r in a) for k in sorted(set(r['selected'] for r in a))},
          p95_deg=float(np.percentile([r['actual_deg'] for r in a],95)),p95_px24=float(np.percentile([r['px24'] for r in a],95)),p95_px500=float(np.percentile([r['px500'] for r in a],95)),max_bound_deg=max(r['bound_deg'] for r in a))
    assert all(r['covered'] for r in rows)
    return {'scope':'synthetic conditional pose; not hardware', 'seeds':[611,947,1403], 'altitudes_deg':[15,30,45,60,75,89.99],'trials_per_seed_altitude':16,'focal_mm':[24,500],'duration_s':60,'synthetic_latitude_deg':35,'summary':summary}
if __name__=='__main__':
    result=run()
    pathlib.Path('results/M2-23.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
