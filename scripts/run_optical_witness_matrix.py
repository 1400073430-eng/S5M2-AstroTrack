"""Synthetic radiometric pulse-window evidence; no physical attachment."""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from astrotrack.optical_witness import decode
from astrotrack.time_bridge import NS,PPM
from astrotrack.exposure_sync import exposure_sync
from scripts.run_exposure_sync_matrix import fixture as timing_fixture

PROFILES={'tight':(1_000_000,20_000,50_000),'moderate':(2_000_000,80_000,200_000),'loose':(5_000_000,200_000,1_000_000)}
FAULTS=('missing_coverage','missing_extreme','saturated','missed_window','contradictory','wrong_calibration','false_row_certificate')

def fixture(profile,scan_ms,seconds,seed,case='normal'):
    rng=np.random.default_rng(seed);width,unc,sb=PROFILES[profile];h=4001
    sid='synthetic-exposure-session';digest='a'*64;start=2*NS;end=start+seconds*NS;scan=scan_ms*1_000_000
    # Independent synthetic ground truth for every row, not sent into decoder.
    truth_s=np.rint(start+np.arange(h)*scan/(h-1)).astype(np.int64)
    truth_e=np.rint(end+np.arange(h)*scan/(h-1)).astype(np.int64)
    if case=='false_row_certificate':
        # Localized unobserved +50ms excursion, invisible at the five measured rows.
        truth_s[450:550]+=50_000_000;truth_e[450:550]+=50_000_000
    def slots(edge,row):
        nominal=start if edge=='start' else end
        begin=nominal-20_000_000
        if case=='missed_window':begin+=150_000_000
        out=[]
        for a in range(begin,begin+80_000_000,width):
            shift=int(rng.integers(-sb,sb+1))
            if case=='wrong_calibration':shift+=5_000_000
            actual=a+shift
            overlap=max(0,min(int(truth_e[row]),actual+width)-max(int(truth_s[row]),actual))
            exact=round(PPM*overlap/width)
            y=int(np.clip(exact+int(rng.integers(-unc,unc+1)),0,PPM))
            if case=='contradictory' and a==begin and edge=='start':y=PPM
            out.append(dict(start_ns=str(a),end_ns=str(a+width),fraction_ppm=y,fraction_uncertainty_ppm=unc,usable=case!='saturated'))
        return out
    indices=[0,1000,2000,3000,4000]
    if case=='missing_extreme':indices=indices[1:]
    bands=[dict(row_index=i,open_slots=slots('start',i),close_slots=slots('end',i)) for i in indices]
    cert=dict(covers='all_unsampled_rows_to_nearest_measured_band',bound_ns=str(math.ceil(scan/8)+2),provenance='synthetic linear scan bound')
    if case=='missing_coverage':cert=None
    return dict(schema_version=1,session_id=sid,frame_sha256=digest,source_kind='synthetic_optical_witness',
      sensor_rows=h,continuous_exposure=True,calibration_provenance='synthetic pulse timing and fraction bounds',
      schedule_equivalent_edge_bound_ns=str(sb),row_coverage_certificate=cert,bands=bands),(truth_s,truth_e)

def run(profile,scan,seconds,seed,case):
    doc,(s,e)=fixture(profile,scan,seconds,seed,case)
    r=decode(doc);row=dict(profile=profile,scan_ms=scan,seconds=seconds,seed=seed,case=case,status=r['status'],reason=r['reason'])
    if r.get('rows'):
        covered=all(x[label]['lower_ns']<=int(arr[x['row_index']])<=x[label]['upper_ns'] for x in r['rows'] for label,arr in [('start',s),('end',e)])
        row['measured_band_truth_covered']=covered
    if r['status']=='conditional_witness':
        w=r['witness'];rb=int(w['row_edge_bound_ns']);coverage=True
        for label,arr in [('start',s),('end',e)]:
            mid=int(w[label]['mono_ns']);radius=int(w[label]['event_uncertainty_ns'])
            coverage &= int(np.min(arr))>=mid-radius-rb and int(np.max(arr))<=mid+radius+rb
        row.update(all_rows_truth_covered=coverage,row_bound_ms=rb/1e6,
            center_start_radius_ms=int(w['start']['event_uncertainty_ns'])/1e6,
            center_end_radius_ms=int(w['end']['event_uncertainty_ns'])/1e6)
        # Pass decoded witness into M2-17 offline. Do not fabricate midpoint star reference.
        b,_=timing_fixture(profile,seconds,500,seed)
        b['witness']=w;b.pop('star_reference',None)
        t=exposure_sync(b)
        row.update(sync_status=t['status'],duration_budget=t.get('duration_budget_status'),duration_bound_px=t.get('duration_only_bound_px'))
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path('results/M2-18.json'));a=p.parse_args()
    cases=list(itertools.product(PROFILES,(0,10,30),(2,30,60),range(5),('normal',)))
    cases+=list(itertools.product(PROFILES,(30,),(60,),range(3),FAULTS))
    rows=[run(*c) for c in cases]
    for suffix,subset in [('normal',[r for r in rows if r['case']=='normal']),('faults',[r for r in rows if r['case']!='normal'])]:
        path=a.output.with_name(a.output.stem+'-'+suffix+a.output.suffix)
        path.write_text('{"rows":[\n'+',\n'.join(json.dumps(r,allow_nan=False,separators=(',',':')) for r in subset)+'\n]}\n')
    example,_=fixture('loose',0,2,0)
    Path('evidence/M2-18-example.json').write_text(json.dumps(example,separators=(',',':'))+'\n')
if __name__=='__main__':main()
