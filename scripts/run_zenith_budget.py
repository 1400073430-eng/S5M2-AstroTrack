import pathlib,sys,json,itertools
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.pose_calibration import camera_to_enu
from astrotrack.pose_fusion import UP,AXES,azimuth,distance
from astrotrack.pose_record import quat,wxyz
from astrotrack.zenith_budget import adaptive_fusion,evaluate
T=10**9
def noise(rng,b):
    v=rng.normal(size=3);v/=np.linalg.norm(v)
    return Rotation.from_rotvec(v*np.radians(rng.uniform(.1*b,b)))
def case(seed,alt):
    rng=np.random.default_rng(seed+round(alt*100))
    r=Rotation.from_matrix(camera_to_enu(rng.uniform(0,360),alt,rng.uniform(-180,180)))
    def rec(**kw):return dict(session_id='s',sample_ns=T,time_radius_ns=0,calibration_valid=True,**kw)
    def pr(q,b,s=False):return rec(frame='camera_to_enu_true',quaternion_wxyz=wxyz(q),bound_deg=b,independent_reference=s)
    p=pr(noise(rng,1.5)*r,1.5)
    g=rec(frame='camera_optical_up',vector=noise(rng,.15).apply(r.inv().apply(UP)).tolist(),bound_deg=.15,static_valid=True)
    s=pr(noise(rng,.04)*r,.04,True)
    headings=[]
    for name,axis in AXES.items():
        v=r.apply(axis)
        if np.linalg.norm(v[:2])>1e-8:
            headings.append(dict(optical_axis=name,azimuth_deg=azimuth(v)+rng.uniform(-.2,.2),bound_deg=.2,true_north=True,calibration_valid=True,target_ns=T,session_id='s'))
    common=dict(session_id='s',target_ns=T,angular_rate_bound_deg_s=0.,phone=p,gravity=g)
    return r,{k:adaptive_fusion(**common,headings=h,star=w) for k,h,w in [
      ('z_only',[h for h in headings if h['optical_axis']=='z'],None),('adaptive_xyz',headings,None),('star',headings,s)]}
def main():
    from collections import Counter
    rows=[]; orientation=[]
    for seed,alt in itertools.product((317,981,2027),(30.,75.,89.,89.9,89.99,90.)):
        truth,ans=case(seed,alt)
        for mode,o in ans.items():
            assert o['status']=='conditional_pose',(mode,o)
            q=quat(o['quaternion_wxyz']);err=distance(q,truth);assert err<=o['bound_deg']+1e-8
            orientation.append(dict(seed=seed,alt=alt,mode=mode,axis=o.get('heading_axis'),bound=o['bound_deg'],error=err))
            for f,s in itertools.product((24,100,500),(15,30,60)):
                rows.append(dict(seed=seed,alt=alt,mode=mode,focal=f,seconds=s,**evaluate(truth,q,f,s)))
    modes=['z_only','adaptive_xyz','star']
    out=dict(scope='synthetic sampled conditional',orientation=orientation,summary={m:dict(poses=sum(x['mode']==m for x in orientation),axis_selection=dict(Counter(str(x['axis']) for x in orientation if x['mode']==m)),
        strict_pass=sum(x['mode']==m and x['strict_pass'] for x in rows),total=sum(x['mode']==m for x in rows)) for m in modes},
        by_setting=[dict(mode=m,focal=f,seconds=s,pass_count=sum(x['strict_pass'] for x in rows if x['mode']==m and x['focal']==f and x['seconds']==s),
          p95_total=float(np.percentile([x['summed_px'] for x in rows if x['mode']==m and x['focal']==f and x['seconds']==s],95))) for m,f,s in itertools.product(modes,(24,100,500),(15,30,60))])
    checks=[]
    for seed,alt in ((317,90.),(981,89.99),(2027,89.9)):
        r,ans=case(seed,alt)
        for f,sec in ((24,60),(100,30),(500,60)):
            q=quat(ans['star']['quaternion_wxyz'])
            a=evaluate(r,q,f,sec,dt=.25); b=evaluate(r,q,f,sec,dt=.125)
            checks.append(dict(seed=seed,alt=alt,focal=f,seconds=sec,delta=abs(a['summed_px']-b['summed_px']),same_gate=a['strict_pass']==b['strict_pass']))
    out['half_step']=checks
    # Retain representative detailed values and compressed full matrix.
    out['columns']=list(rows[0])
    for f in (24,100,500):
        data=dict(columns=out['columns'],rows=[[r[k] for k in out['columns']] for r in rows if r['focal']==f])
        pathlib.Path(f'results/M2-24-{f}.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
    pathlib.Path('results/M2-24.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('rows','columns','orientation')},indent=2))
if __name__=='__main__':main()
