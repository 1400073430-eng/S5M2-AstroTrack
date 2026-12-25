"""Integer-nanosecond offline timestamp validation. No device I/O.
Anchor uncertainty and drift bounds are externally supplied hypotheses.
"""
import argparse,itertools,json,re
from pathlib import Path
import numpy as np
from .reference_bound import reference_bound

NS=1_000_000_000
PPM=1_000_000
MAX_AGE=120*NS
PROFILES={'tight':(200_000,1_000_000,30),'moderate':(2_000_000,10_000_000,100),'loose':(20_000_000,50_000_000,300)}

def ns(value):
    # Strings protect POSIX epoch nanoseconds from JSON/JavaScript double rounding.
    if not isinstance(value,str) or not re.fullmatch(r'0|[1-9][0-9]{0,18}',value):
        raise ValueError('nanoseconds must be canonical nonnegative decimal strings')
    v=int(value)
    if v>2**63-1:raise ValueError('nanosecond value out of int64 range')
    return v

def ceil_rate(delta,ppm):
    if not isinstance(ppm,int) or isinstance(ppm,bool) or not 0<=ppm<=10000:
        raise ValueError('rate bound must be integer ppm 0..10000')
    return (delta*ppm+PPM-1)//PPM

def bridge(record,query):
    """Return interval for event UTC_POSIX ns, not a clock correction.
    A common incorrect anchor certificate can appear consistent.
    """
    if record.get('schema_version')!=1 or record.get('clock')!='elapsedRealtimeNanos' or record.get('utc_scale')!='UTC_POSIX':
        return {'status':'invalid','reason':'clock_or_schema'}
    sid=record.get('session_id')
    if not isinstance(sid,str) or not sid or query.get('session_id')!=sid:
        return {'status':'invalid','reason':'session_mismatch'}
    ppm=record.get('rate_bound_ppm')
    if ppm is None:return {'status':'unknown','reason':'missing_rate_certificate'}
    try:
        ceil_rate(0,ppm)
        t=ns(query['mono_ns']);e=ns(query['event_uncertainty_ns'])
        intervals=[];ages=[];last=-1;unknown=0
        for a in record['anchors']:
            if a.get('session_id')!=sid:return {'status':'invalid','reason':'session_mismatch'}
            lo,hi,u=map(ns,(a['mono_before_ns'],a['mono_after_ns'],a['utc_ns']))
            if not last<lo<=hi:return {'status':'invalid','reason':'unordered_or_overlapping_anchors'}
            last=hi
            if a.get('utc_uncertainty_ns') is None:
                unknown+=1;continue
            source=ns(a['utc_uncertainty_ns'])
            mid=(lo+hi)//2;r=max(mid-lo,hi-mid)
            delta=t-mid
            error=source+r+e+ceil_rate(abs(delta)+r+e,ppm)
            intervals.append((u+delta-error,u+delta+error))
            ages.append(abs(delta)+e+r)
        if not intervals:return {'status':'unknown','reason':'missing_utc_certificate'}
        low=max(a for a,_ in intervals);high=min(b for _,b in intervals)
        if low>high:return {'status':'inconsistent','reason':'disjoint_anchor_intervals'}
        if min(ages)>MAX_AGE:return {'status':'stale','reason':'nearest_anchor_too_old'}
        if low<0 or high>2**63-1:return {'status':'invalid','reason':'utc_range'}
        center=(low+high)//2;radius=max(center-low,high-center)
        return {'status':'bounded','utc_lower_ns':str(low),'utc_upper_ns':str(high),
                'utc_center_ns':str(center),'utc_radius_ns':str(radius),
                'certified_anchor_count':len(intervals),'uncertified_anchor_count':unknown}
    except (ValueError,TypeError,KeyError,OverflowError):
        return {'status':'invalid','reason':'invalid_record'}

def relative_duration(start,end,ppm):
    if ppm is None:return {'status':'unknown','reason':'missing_rate_certificate'}
    if not start.get('session_id') or start.get('session_id')!=end.get('session_id'):
        return {'status':'invalid','reason':'session_mismatch'}
    try:
        delta=ns(end['mono_ns'])-ns(start['mono_ns'])
        e=ns(start['event_uncertainty_ns'])+ns(end['event_uncertainty_ns'])
        if delta<=e:return {'status':'invalid','reason':'ambiguous_event_order'}
        r=e+ceil_rate(delta+e,ppm)
        return {'status':'bounded','duration_lower_ns':str(max(0,delta-r)),
                'duration_upper_ns':str(delta+r),'duration_radius_ns':str(r)}
    except (ValueError,TypeError,KeyError):return {'status':'invalid','reason':'invalid_record'}

def synth(case,profile,seed):
    r=np.random.default_rng(seed)
    bracket,source,rate=PROFILES[profile]
    base=1_800_000_000*NS;sid='synthetic-session'
    drift=int(r.integers(-int(rate*.8),int(rate*.8)+1))
    if case=='bad_rate_certificate':drift=rate*10
    def truth(t):return base+t+(t*drift)//PPM
    anchors=[]
    for i,mid in enumerate((NS,31*NS,61*NS)):
        actual=mid+int(r.integers(-bracket//2,bracket//2+1))
        u=truth(actual)+int(r.integers(-source,source+1))
        if case=='wall_jump' and i>=2:u+=NS
        if case=='common_false_certificate':u+=500_000_000
        anchors.append(dict(session_id=sid,mono_before_ns=str(mid-bracket//2),mono_after_ns=str(mid+bracket//2),
                            utc_ns=str(u),utc_uncertainty_ns=None if case=='no_utc_certificate' else str(source)))
    if case=='reordered':anchors[1],anchors[2]=anchors[2],anchors[1]
    record=dict(schema_version=1,clock='elapsedRealtimeNanos',utc_scale='UTC_POSIX',session_id=sid,
                rate_bound_ppm=None if case=='no_rate_certificate' else rate,anchors=anchors)
    t=400*NS if case=='stale' else 46*NS
    query=dict(session_id='new-synthetic-session' if case=='reboot' else sid,mono_ns=str(t),event_uncertainty_ns='1000000')
    q_actual=t+int(r.integers(-1_000_000,1_000_001))
    result=bridge(record,query)
    start=dict(session_id=sid,mono_ns=str(NS),event_uncertainty_ns='1000000')
    end=dict(session_id=sid,mono_ns=str(61*NS),event_uncertainty_ns='1000000')
    dt=relative_duration(start,end,record['rate_bound_ppm'])
    actual_start=NS+int(r.integers(-1_000_000,1_000_001));actual_end=61*NS+int(r.integers(-1_000_000,1_000_001))
    true_duration=truth(actual_end)-truth(actual_start)
    b=result['status']=='bounded';d=dt['status']=='bounded'
    return dict(case=case,profile=profile,seed=seed,actual_rate_ppm=drift,utc_status=result['status'],reason=result.get('reason',''),utc_radius_ms=int(result['utc_radius_ns'])/1e6 if b else None,
                utc_truth_covered=int(result['utc_lower_ns'])<=truth(q_actual)<=int(result['utc_upper_ns']) if b else None,
                duration_status=dt['status'],duration_radius_ms=int(dt['duration_radius_ns'])/1e6 if d else None,
                duration_truth_covered=int(dt['duration_lower_ns'])<=true_duration<=int(dt['duration_upper_ns']) if d else None,
                duration_only_500mm_bound_px=reference_bound(500,60,0,int(dt['duration_radius_ns'])/NS) if d else None)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,default=Path('results/M2-03.json'))
    p.add_argument('--input',type=Path,help='JSON object with record and query; offline validation only')
    a=p.parse_args()
    if a.input:
        v=json.loads(a.input.read_text())
        print(json.dumps(bridge(v['record'],v['query']),indent=2))
        return
    rows=[synth(*args) for args in itertools.product(('normal','wall_jump','no_utc_certificate','no_rate_certificate','reboot','stale','reordered','bad_rate_certificate','common_false_certificate'),PROFILES,range(40))]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(len(rows),'synthetic timestamp cases')
if __name__=='__main__':main()
