"""Offline exposure-event pairing. No shutter control or invented hardware certificate."""
import argparse,hashlib,json,math,re
from pathlib import Path
from .time_bridge import ns,bridge,relative_duration,NS
from .pose_record import validate_pair,MAX_GAP_NS
from .reference_bound import reference_bound

def _hash(x):
    return isinstance(x,str) and re.fullmatch(r'[0-9a-f]{64}',x) is not None

def exposure_sync(bundle):
    """Bound all-row start/end using independently declared witness uncertainty.

    Only conditional coverage and candidates; file timestamps are not exposure edges.
    """
    try:
        if bundle.get('schema_version')!=1:raise ValueError('schema')
        clock=bundle['clock_record'];sid=clock['session_id'];frame=bundle['frame_sha256']
        w=bundle['witness']
        if not _hash(frame) or w.get('frame_sha256')!=frame:raise ValueError('frame_digest_mismatch')
        if w.get('source_kind') not in ('synthetic_optical_witness','external_calibrated_exposure_witness'):
            return dict(status='unavailable',reason='no_independent_exposure_witness',actual_camera_verified=False)
        if not isinstance(w.get('provenance'),str) or not w['provenance'].strip():raise ValueError('missing_witness_provenance')
        if w.get('scope')!='all_rows' or w.get('row_edge_bound_ns') is None:
            return dict(status='unavailable',reason='row_exposure_skew_unknown',actual_camera_verified=False)
        row=ns(w['row_edge_bound_ns'])
        events=[]
        for label in ('start','end'):
            e=w[label]
            if e.get('session_id')!=sid or e.get('edge')!=label:raise ValueError('witness_edge_or_session_mismatch')
            t=ns(e['mono_ns']);err=ns(e['event_uncertainty_ns'])+row
            if t<err:raise ValueError('negative_mono_interval')
            events.append(dict(session_id=sid,mono_ns=str(t),event_uncertainty_ns=str(err)))
        s,e=events;lo,hi=ns(s['mono_ns']),ns(e['mono_ns'])
        se,ee=ns(s['event_uncertainty_ns']),ns(e['event_uncertainty_ns'])
        duration=relative_duration(s,e,clock.get('rate_bound_ppm'))
        if duration['status']!='bounded':return dict(status='unavailable',reason='duration_'+duration['status'],actual_camera_verified=False)
        # Mid-time interval from two edge uncertainty intervals; integer arithmetic.
        ml=(lo+hi-se-ee)//2;mh=(lo+hi+se+ee+1)//2;mid=(ml+mh)//2;me=max(mid-ml,mh-mid)
        q=dict(session_id=sid,mono_ns=str(mid),event_uncertainty_ns=str(me))
        times=dict(start=bridge(clock,s),end=bridge(clock,e),midpoint=bridge(clock,q))
        for k,t in times.items():
            if t['status']!='bounded':return dict(status='unavailable',reason=k+'_utc_'+t['status'],actual_camera_verified=False)
        # Conservative complete-exposure pose timestamp coverage. This alone is not orientation accuracy.
        poses=bundle['pose_samples'];arr=[]
        for p in poses:
            if p.get('session_id')!=sid:raise ValueError('pose_session_mismatch')
            pt,pe=ns(p['mono_ns']),ns(p['event_uncertainty_ns'])
            if pt<pe or (arr and pt<=arr[-1][0]):raise ValueError('invalid_pose_time_order')
            arr.append((pt,pe))
        if len(arr)<2 or arr[0][0]+arr[0][1]>lo-se or arr[-1][0]-arr[-1][1]<hi+ee:
            return dict(status='unavailable',reason='exposure_outside_pose_coverage',actual_camera_verified=False)
        # Only gaps intersecting exposure matter. Include endpoint uncertainties.
        gaps=[b[0]-a[0]+a[1]+b[1] for a,b in zip(arr,arr[1:]) if b[0]+b[1]>=lo-se and a[0]-a[1]<=hi+ee]
        if not gaps or max(gaps)>MAX_GAP_NS:return dict(status='unavailable',reason='pose_gap_during_exposure',actual_camera_verified=False)
        focal=float(bundle['focal_mm']);target=ns(bundle['requested_duration_ns'])
        if not math.isfinite(focal) or not 14<=focal<=500 or not NS<=target<=120*NS:raise ValueError('invalid_focal_or_duration')
        dlo,dhi=ns(duration['duration_lower_ns']),ns(duration['duration_upper_ns'])
        delta=max(abs(dlo-target),abs(dhi-target))
        px=reference_bound(focal,target/NS,0,delta/NS)
        out=dict(status='conditional_timing',reason='',frame_sha256=frame,source_kind=w['source_kind'],midpoint_event=q,
                 start_utc=times['start'],end_utc=times['end'],midpoint_utc=times['midpoint'],duration=duration,
                 target_duration_ns=str(target),maximum_duration_deviation_ns=str(delta),duration_only_bound_px=px,
                 duration_budget_status='pass' if px<=.15 else 'fail',maximum_pose_gap_ns=str(max(gaps)),
                 pose_reference=None,actual_camera_verified=False)
        ref=bundle.get('star_reference')
        # A long integrated image is not an instantaneous reference unless independently justified.
        if ref is not None:
            if ref.get('frame_sha256')!=frame:raise ValueError('star_reference_digest_mismatch')
            if ref.get('midpoint_reference_condition')!='independently_bounded' or not ref.get('midpoint_provenance'):
                out['pose_reference']=dict(status='unavailable',reason='integrated_image_midpoint_not_certified')
            elif any(ref.get(k)!=q[k] for k in q):
                out['pose_reference']=dict(status='unavailable',reason='star_reference_event_mismatch')
            else:
                out['pose_reference']=validate_pair(dict(schema_version=1,clock_record=clock,reference=ref,pose_samples=poses,
                      angular_rate_bound_deg_s=bundle.get('angular_rate_bound_deg_s')))
        return out
    except (TypeError,ValueError,KeyError,OverflowError,AttributeError) as ex:
        return dict(status='invalid',reason=str(ex)[:160],actual_camera_verified=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--raw',type=Path,help='optional local RAW digest check');p.add_argument('--output',type=Path)
    a=p.parse_args();data=json.loads(a.input.read_text())
    if a.raw and hashlib.sha256(a.raw.read_bytes()).hexdigest()!=data.get('frame_sha256'):
        result=dict(status='invalid',reason='local_raw_digest_mismatch',actual_camera_verified=False)
    else:result=exposure_sync(data)
    txt=json.dumps(result,indent=2,allow_nan=False)+'\n'
    if a.output:a.output.write_text(txt)
    else:print(txt,end='')
if __name__=='__main__':main()
