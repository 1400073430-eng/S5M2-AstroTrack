"""Independent synthetic edge truth; not a connected-camera timing measurement."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from astrotrack.exposure_sync import exposure_sync
from astrotrack.time_bridge import NS,PPM
PROFILES={'tight':(100_000,1_000_000,30,150_000),'moderate':(2_000_000,10_000_000,100,2_000_000),'loose':(20_000_000,50_000_000,300,10_000_000)}
FAULTS=('command','row_unknown','wrong_digest','missing_rate','utc_jump','gap','reboot','reversed','late_reference','uncertified_midpoint','common_false_clock')

def fixture(profile,seconds,focal,seed,case='normal'):
    rng=np.random.default_rng(seed)
    edge,utc,ppm,row=PROFILES[profile];sid='synthetic-exposure-session';digest='a'*64
    start=2*NS;end=start+seconds*NS
    rate=int(rng.integers(-ppm,ppm+1));base=1_800_000_000*NS
    truth=lambda t:base+t+(t*rate)//PPM
    anchors=[]
    for t in (NS,end+NS):
        actual=t+int(rng.integers(-100_000,100_001))
        u=truth(actual)+int(rng.integers(-utc,utc+1))
        if case=='utc_jump' and t!=NS:u+=NS
        if case=='common_false_clock':u+=NS
        anchors.append(dict(session_id=sid,mono_before_ns=str(t-100_000),mono_after_ns=str(t+100_000),utc_ns=str(u),utc_uncertainty_ns=str(utc)))
    clock=dict(schema_version=1,session_id=sid,clock='elapsedRealtimeNanos',utc_scale='UTC_POSIX',rate_bound_ppm=None if case=='missing_rate' else ppm,anchors=anchors)
    w=dict(frame_sha256=digest,source_kind='synthetic_optical_witness',provenance='synthetic independent edge fixture',
          scope='all_rows',row_edge_bound_ns=str(row),start=dict(session_id=sid,edge='start',mono_ns=str(start),event_uncertainty_ns=str(edge)),
          end=dict(session_id=sid,edge='end',mono_ns=str(end),event_uncertainty_ns=str(edge)))
    actual_start=start+int(rng.integers(-edge-row,edge+row+1));actual_end=end+int(rng.integers(-edge-row,edge+row+1))
    mid=(start+end)//2;me=edge+row
    poses=[]
    for t in range(start-300_000_000,end+300_000_001,100_000_000):
        if case=='gap' and abs(t-mid)<300_000_000:continue
        poses.append(dict(session_id=sid,mono_ns=str(t),event_uncertainty_ns='100000',frame='phone_to_enu',
             north_mode='true_native',quaternion_wxyz=[1,0,0,0],orientation_uncertainty_deg=.02))
    ref=dict(frame_sha256=digest,session_id=sid,mono_ns=str(mid),event_uncertainty_ns=str(me),frame='camera_to_enu_true',
        source_kind='synthetic_independent_reference',orientation_uncertainty_deg=.01,quaternion_wxyz=[1,0,0,0],
        midpoint_reference_condition='independently_bounded',midpoint_provenance='synthetic stationary camera')
    if case=='command':w['source_kind']='remote_shutter_command'
    if case=='row_unknown':w['row_edge_bound_ns']=None
    if case=='wrong_digest':w['frame_sha256']='b'*64
    if case=='reboot':w['end']['session_id']='another-session'
    if case=='reversed':w['end']['mono_ns']=str(start-1)
    if case=='late_reference':ref['mono_ns']=str(mid+NS)
    if case=='uncertified_midpoint':ref['midpoint_reference_condition']='unknown'
    bundle=dict(schema_version=1,frame_sha256=digest,witness=w,clock_record=clock,pose_samples=poses,
        focal_mm=focal,requested_duration_ns=str(seconds*NS),star_reference=ref,angular_rate_bound_deg_s=.1)
    return bundle,(truth(actual_start),truth(actual_end))

def run(profile,seconds,focal,seed,case):
    b,(s,e)=fixture(profile,seconds,focal,seed,case)
    r=exposure_sync(b);row=dict(profile=profile,seconds=seconds,focal_mm=focal,seed=seed,case=case,status=r['status'],reason=r['reason'])
    if r['status']=='conditional_timing':
        d=r['duration'];mid=(s+e)//2
        coverage=all(int(r[k+'_utc']['utc_lower_ns'])<=v<=int(r[k+'_utc']['utc_upper_ns']) for k,v in [('start',s),('end',e),('midpoint',mid)])
        row.update(utc_truth_covered=coverage,duration_truth_covered=int(d['duration_lower_ns'])<=e-s<=int(d['duration_upper_ns']),
            duration_radius_ms=int(d['duration_radius_ns'])/1e6,midpoint_utc_radius_ms=int(r['midpoint_utc']['utc_radius_ns'])/1e6,
            duration_bound_px=r['duration_only_bound_px'],budget=r['duration_budget_status'],
            pose_status=r['pose_reference']['status'] if r['pose_reference'] else None,pose_reason=r['pose_reference'].get('reason') if r['pose_reference'] else None)
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path('results/M2-17.json'));a=p.parse_args()
    cases=list(itertools.product(PROFILES,(2,30,60,120),(24,100,500),range(4),('normal',)))
    cases+=list(itertools.product(PROFILES,(60,),(24,500),range(2),FAULTS))
    rows=[run(*c) for c in cases]
    for suffix,subset in [('normal',[r for r in rows if r['case']=='normal']),('faults',[r for r in rows if r['case']!='normal'])]:
        path=a.output.with_name(a.output.stem+'-'+suffix+a.output.suffix)
        path.write_text('{"rows":[\n'+',\n'.join(json.dumps(r,allow_nan=False,separators=(',',':')) for r in subset)+'\n]}\n')
    b,_=fixture('tight',2,24,0)
    Path('evidence/M2-17-example.json').write_text(json.dumps(b,indent=2)+'\n')
if __name__=='__main__':main()
