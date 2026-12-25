"""Paired exposure duration vs row midpoint, known synthetic full-row truth."""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from astrotrack.optical_witness import decode
from astrotrack.row_timing import compute
from astrotrack.time_bridge import NS,PPM,relative_duration
from astrotrack.reference_bound import reference_bound
from scripts.run_optical_witness_matrix import fixture,PROFILES

RATES={'tight':30,'moderate':100,'loose':300}

def create(profile,scan,seconds,seed,mode,case='normal'):
    record,(s,e)=fixture(profile,scan,seconds,seed)
    h=record['sensor_rows'];end_scan=scan if mode=='shared' else scan/2
    if mode!='shared':
        e=np.rint(2*NS+seconds*NS+np.arange(h)*end_scan*1e6/(h-1)).astype(np.int64)
        width,unc,sb=PROFILES[profile];rng=np.random.default_rng(30000+seed)
        for b in record['bands']:
            y=b['row_index'];slots=[]
            for a in range(2*NS+seconds*NS-20_000_000,2*NS+seconds*NS+60_000_000,width):
                shift=int(rng.integers(-sb,sb+1));actual=a+shift
                overlap=max(0,min(int(e[y]),actual+width)-max(int(s[y]),actual))
                val=int(np.clip(round(PPM*overlap/width)+int(rng.integers(-unc,unc+1)),0,PPM))
                slots.append(dict(start_ns=str(a),end_ns=str(a+width),fraction_ppm=val,fraction_uncertainty_ppm=unc,usable=True))
            b['close_slots']=slots
    bound=math.ceil(abs(scan-end_scan)*1e6/8)+2
    record['row_duration_certificate']=dict(covers='all_unsampled_rows_duration_to_nearest_measured_band',bound_ns=str(bound),provenance='synthetic known paired row model')
    if case=='no_duration_certificate':record.pop('row_duration_certificate')
    if case=='no_row_certificate':record['row_coverage_certificate']=None
    if case=='bad_duration_certificate':record['row_duration_certificate']['covers']='wrong_scope'
    if case=='false_duration_certificate':
        # Unmeasured rows close to observed row 1000, local 8ms length change remains covered by extended
        # 9ms edge bound, but not the paired-duration certificate.
        e[990:1000]+=8_000_000
        # Keep edge coverage bound honest; independently measured edge variation can be larger.
        record['row_coverage_certificate']['bound_ns']='9000000'
    clock=dict(session_id=record['session_id'],clock='elapsedRealtimeNanos',rate_bound_ppm=RATES[profile])
    return record,clock,s,e

def run(profile,scan,seconds,focal,seed,mode,case):
    rec,clock,s,e=create(profile,scan,seconds,seed,mode,case)
    r=compute(rec,clock,focal,str(seconds*NS));row=dict(profile=profile,scan_ms=scan,seconds=seconds,focal_mm=focal,seed=seed,scan_mode=mode,case=case,status=r['status'],reason=r['reason'])
    if r['status']!='conditional_row_timing':return row
    rate=RATES[profile] if seed%2 else -RATES[profile]
    # Simulate physical time scale anywhere inside declared rate bound.
    d=e-s;dtrue=d+(d*rate)//PPM
    mid=(s+e)/2.;diff=np.abs(mid-mid[(len(mid)-1)//2]);true_mid=float(diff.max()*(1+rate/PPM))
    covered=int(r['duration_lower_ns'])<=int(dtrue.min()) and int(r['duration_upper_ns'])>=int(dtrue.max())
    w=decode(rec)['witness'];extra=int(w['row_edge_bound_ns'])
    old=[]
    for k in ('start','end'):
        a=dict(w[k]);a['event_uncertainty_ns']=str(int(a['event_uncertainty_ns'])+extra);old.append(a)
    d0=relative_duration(*old,clock['rate_bound_ppm'])
    target=seconds*NS
    old_dev=max(abs(int(d0['duration_lower_ns'])-target),abs(int(d0['duration_upper_ns'])-target))
    old_px=reference_bound(focal,seconds,0,old_dev/NS)
    row.update(duration_mode=r['duration_mode'],duration_truth_covered=bool(covered),midpoint_truth_covered=true_mid<=int(r['row_midpoint_offset_bound_ns']),
        old_duration_px=old_px,new_duration_px=r['duration_only_bound_px'],midpoint_px=r['uncorrected_midpoint_displacement_bound_px'],
        old_budget='pass' if old_px<=.15 else 'fail',new_budget=r['duration_budget'],midpoint_screen=r['midpoint_screen'],
        duration_deviation_ms=int(r['maximum_duration_deviation_ns'])/1e6,midpoint_bound_ms=int(r['row_midpoint_offset_bound_ns'])/1e6)
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path('results/M2-19.json'));a=p.parse_args()
    cases=[(p,s,t,f,i,m,'normal') for p,s,t,f,i,m in itertools.product(PROFILES,(0,10,30),(2,30,60),(24,100,500),range(2),('shared','differential')) if s or m=='shared']
    cases+=list(itertools.product(PROFILES,(30,),(60,),(500,),range(2),('shared',),('no_duration_certificate','no_row_certificate','bad_duration_certificate','false_duration_certificate')))
    rows=[run(*c) for c in cases]
    for suffix,subset in [(p,[r for r in rows if r['case']=='normal' and r['profile']==p]) for p in PROFILES]+[('faults',[r for r in rows if r['case']!='normal'])]:
        path=a.output.with_name(a.output.stem+'-'+suffix+a.output.suffix);path.write_text('{"rows":[\n'+',\n'.join(json.dumps(r,allow_nan=False,separators=(',',':')) for r in subset)+'\n]}\n')
    rec,clock,*_=create('loose',10,2,0,'shared')
    Path('evidence/M2-19-example.json').write_text(json.dumps(dict(optical_record=rec,clock_record=clock,focal_mm=500,requested_duration_ns=str(2*NS)),separators=(',',':'))+'\n')
if __name__=='__main__':main()
