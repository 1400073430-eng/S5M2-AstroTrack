"""Offline decoding of calibrated one-hot optical exposure-edge slots.

Requires independent pulse timing/radiometry and single continuous exposure.
No optical hardware drive, no camera interface, no measured certificate implied.
"""
import argparse,json,re
from pathlib import Path
from .time_bridge import ns,PPM

def _ppm(x):
    if type(x)!=int or not 0<=x<=PPM:raise ValueError('fraction must be integer ppm 0..1000000')
    return x

def edge_interval(slots,edge,schedule_bound):
    """Intersect overlap inequalities; integer outward rounding."""
    if edge not in ('start','end'):raise ValueError('invalid edge')
    lower=[];upper=[];first=None;last=None;usable=0;positive=False
    for slot in slots:
        a=ns(slot['start_ns']);b=ns(slot['end_ns']);d=b-a
        if d<=0 or (last is not None and a<last):raise ValueError('slot overlap or order')
        if first is None:first=a
        last=b
        if not slot.get('usable',False):continue
        y=_ppm(slot['fraction_ppm']);err=_ppm(slot['fraction_uncertainty_ppm'])
        l=max(0,y-err);u=min(PPM,y+err);usable+=1
        positive|=l>0
        if edge=='start':
            if u<PPM:lower.append(b-(u*d+PPM-1)//PPM-schedule_bound)
            if l>0:upper.append(b-l*d//PPM+schedule_bound)
        else:
            if l>0:lower.append(a+l*d//PPM-schedule_bound)
            if u<PPM:upper.append(a+(u*d+PPM-1)//PPM+schedule_bound)
    if not lower or not upper or not positive or usable<2:return None
    lo=max(lower);hi=min(upper)
    if lo>hi:raise ValueError('contradictory_optical_slots')
    if lo<0:return None
    return dict(lower_ns=lo,upper_ns=hi,window_start_ns=first,window_end_ns=last,usable_slots=usable)

def decode(record):
    try:
        if record.get('schema_version')!=1:raise ValueError('schema')
        sid=record['session_id'];digest=record['frame_sha256']
        if not isinstance(sid,str) or not sid or not isinstance(digest,str) or not re.fullmatch('[0-9a-f]{64}',digest):raise ValueError('bad_session_or_digest')
        kind=record.get('source_kind')
        if kind not in ('synthetic_optical_witness','external_calibrated_exposure_witness'):
            return dict(status='unavailable',reason='uncalibrated_optical_source')
        if record.get('continuous_exposure') is not True or not record.get('calibration_provenance') or record.get('schedule_equivalent_edge_bound_ns') is None:
            return dict(status='unavailable',reason='missing_calibrated_pulse_or_continuity')
        sb=ns(record['schedule_equivalent_edge_bound_ns'])
        rows=[];last=-1;h=record['sensor_rows']
        if type(h)!=int or h<3:raise ValueError('bad_sensor_rows')
        for r in record['bands']:
            i=r['row_index']
            if type(i)!=int or not last<i<h:raise ValueError('row order or range')
            last=i
            s=edge_interval(r['open_slots'],'start',sb);e=edge_interval(r['close_slots'],'end',sb)
            if s is None or e is None:return dict(status='unavailable',reason='unbounded_edge',row_index=i)
            # Opposite edge must be outside the coded window; non-overlap and positive observation in both required.
            if s['window_end_ns']+sb>=e['window_start_ns']-sb or s['upper_ns']>=e['window_start_ns']-sb or e['lower_ns']<=s['window_end_ns']+sb:
                return dict(status='unavailable',reason='edge_windows_not_separated',row_index=i)
            rows.append(dict(row_index=i,start=s,end=e))
        if len(rows)<3:return dict(status='unavailable',reason='too_few_bands')
        center=next((r for r in rows if r['row_index']==(h-1)//2),None)
        if center is None:return dict(status='unavailable',reason='center_band_missing')
        cert=record.get('row_coverage_certificate')
        # Do not infer rolling-shutter behaviour from sparse bands. The certificate
        # must cover every unsampled row against some measured band.
        if not isinstance(cert,dict) or cert.get('covers')!='all_unsampled_rows_to_nearest_measured_band' or not cert.get('provenance') or cert.get('bound_ns') is None:
            return dict(status='bands_only',reason='unsampled_row_bound_missing',rows=rows,witness=None)
        if rows[0]['row_index']!=0 or rows[-1]['row_index']!=h-1:return dict(status='bands_only',reason='sensor_extreme_rows_missing',rows=rows,witness=None)
        extension=ns(cert['bound_ns']);edges={};row_bound=0
        for label in ('start','end'):
            c=center[label];mid=(c['lower_ns']+c['upper_ns'])//2
            radius=max(mid-c['lower_ns'],c['upper_ns']-mid)
            # Difference from true center edge to true measured band edge and additional unsampled row bound.
            row_bound=max(row_bound,max(max(abs(r[label]['lower_ns']-c['upper_ns']),abs(r[label]['upper_ns']-c['lower_ns'])) for r in rows)+extension)
            edges[label]=dict(session_id=sid,edge=label,mono_ns=str(mid),event_uncertainty_ns=str(radius))
        w=dict(frame_sha256=digest,source_kind=kind,provenance=record['calibration_provenance']+'; '+cert['provenance'],
            scope='all_rows',row_edge_bound_ns=str(row_bound),**edges)
        return dict(status='conditional_witness',reason='',rows=rows,witness=w,actual_camera_verified=False)
    except (ValueError,TypeError,KeyError,OverflowError,AttributeError) as e:
        return dict(status='invalid',reason=str(e)[:180],actual_camera_verified=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path);a=p.parse_args()
    s=json.dumps(decode(json.loads(a.input.read_text())),indent=2,allow_nan=False)+'\n'
    if a.output:a.output.write_text(s)
    else:print(s,end='')
if __name__=='__main__':main()
