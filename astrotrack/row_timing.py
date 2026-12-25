"""Same-row exposure duration and row-midpoint offsets, independent conditional bounds."""
import argparse,json,math
from pathlib import Path
from .optical_witness import decode
from .time_bridge import ns,ceil_rate,NS
from .reference_bound import reference_bound

def _duration(s,e):
    return e['lower_ns']-s['upper_ns'],e['upper_ns']-s['lower_ns']

def _midpoint(s,e):
    return (s['lower_ns']+e['lower_ns'])//2,(s['upper_ns']+e['upper_ns']+1)//2

def compute(record,clock,focal,requested_ns):
    try:
        r=decode(record)
        if r['status']!='conditional_witness':return dict(status='unavailable',reason=r['reason'],actual_camera_verified=False)
        if clock.get('session_id')!=record['session_id'] or clock.get('clock')!='elapsedRealtimeNanos':raise ValueError('clock_session_mismatch')
        ppm=clock.get('rate_bound_ppm')
        if ppm is None:return dict(status='unavailable',reason='missing_clock_rate_bound',actual_camera_verified=False)
        ceil_rate(0,ppm)
        if not math.isfinite(focal) or not 14<=focal<=500:raise ValueError('invalid_focal')
        target=ns(requested_ns)
        if not NS<=target<=120*NS:raise ValueError('invalid_requested_duration')
        ext=ns(record['row_coverage_certificate']['bound_ns'])
        # A separate certificate bounds same-row duration variation to nearest measured band,
        # on the monotonic clock. Never infer it from sampled rows or shared start/end delay.
        dc=record.get('row_duration_certificate');d_ext=2*ext;mode='independent_edges'
        if dc is not None:
            if not isinstance(dc,dict) or dc.get('covers')!='all_unsampled_rows_duration_to_nearest_measured_band' or not dc.get('provenance') or dc.get('bound_ns') is None:
                raise ValueError('invalid_duration_certificate')
            declared=ns(dc['bound_ns'])
            if declared<d_ext:mode='independent_paired_duration';d_ext=declared
        rows=[]
        for band in r['rows']:
            s,e=band['start'],band['end']
            lo,hi=_duration(s,e);ml,mh=_midpoint(s,e)
            if hi<=0 or lo<=0:raise ValueError('nonpositive_row_duration')
            rows.append(dict(row_index=band['row_index'],duration_mono_lower_ns=lo,duration_mono_upper_ns=hi,midpoint_mono_lower_ns=ml,midpoint_mono_upper_ns=mh))
        dl=min(x['duration_mono_lower_ns'] for x in rows)-d_ext
        dh=max(x['duration_mono_upper_ns'] for x in rows)+d_ext
        if dl<=0:raise ValueError('unbounded_row_duration')
        drift=ceil_rate(dh,ppm)
        dlow,dhigh=dl-drift,dh+drift
        if dlow<=0:raise ValueError('nonpositive_physical_duration')
        center=next(x for x in rows if x['row_index']==(record['sensor_rows']-1)//2)
        # Mean of two edge offsets; each independently bounded by ext.
        midlo=min(x['midpoint_mono_lower_ns'] for x in rows)-ext-center['midpoint_mono_upper_ns']
        midhi=max(x['midpoint_mono_upper_ns'] for x in rows)+ext-center['midpoint_mono_lower_ns']
        midmax=max(abs(midlo),abs(midhi));midmax+=ceil_rate(midmax,ppm)
        dev=max(abs(dlow-target),abs(dhigh-target))
        dur_px=reference_bound(focal,target/NS,0,dev/NS)
        mid_px=reference_bound(focal,target/NS,0,midmax/NS)
        # Untreated sidereal displacement scale at row midpoint, separate from duration.
        return dict(status='conditional_row_timing',reason='',duration_mode=mode,rows=rows,
            duration_lower_ns=str(dlow),duration_upper_ns=str(dhigh),maximum_duration_deviation_ns=str(dev),
            row_midpoint_offset_bound_ns=str(midmax),duration_only_bound_px=dur_px,
            uncorrected_midpoint_displacement_bound_px=mid_px,duration_budget='pass' if dur_px<=.15 else 'fail',
            midpoint_screen='pass' if mid_px<=.15 else 'fail',actual_camera_verified=False)
    except (ValueError,TypeError,KeyError,OverflowError,AttributeError,StopIteration) as e:
        return dict(status='invalid',reason=str(e)[:180],actual_camera_verified=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path);a=p.parse_args()
    d=json.loads(a.input.read_text());r=compute(d['optical_record'],d['clock_record'],d['focal_mm'],d['requested_duration_ns'])
    txt=json.dumps(r,indent=2,allow_nan=False)+'\n'
    if a.output:a.output.write_text(txt)
    else:print(txt,end='')
if __name__=='__main__':main()
