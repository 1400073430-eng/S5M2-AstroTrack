"""Read-only diagnostics for Android clock samples (M2-48).
No device requests, no geographic coordinates, no independent time certificate.
"""
import argparse,json,math,statistics
from pathlib import Path
GPS_EPOCH_NS=315964800000000000
NS=1_000_000_000
def integer(v):
    if isinstance(v,bool) or not isinstance(v,(str,int)):raise ValueError('bad integer')
    return int(v)
def number(v):
    if isinstance(v,bool) or not isinstance(v,(float,int)):raise ValueError('bad number')
    x=float(v)
    if not math.isfinite(x):raise ValueError('nonfinite')
    return x
def p95(v):
    if not v:return None
    return sorted(v)[max(0,math.ceil(len(v)*.95)-1)]
def summary(v):
    if not v:return dict(count=0,median_ms=None,p95_ms=None,max_ms=None)
    return dict(count=len(v),median_ms=statistics.median(v)/1e6,p95_ms=p95(v)/1e6,max_ms=max(v)/1e6)
def series(s):
    # Offset samples expressed relative to a monotonic epoch. The offsets
    # remain signed integer nanoseconds; never cast UTC epoch ns to float.
    if len(s)<2:return dict(count=len(s),span_s=0,offset_span_ms=None,max_gap_ms=None,relative_60s_ms=None,relative_300s_ms=None)
    t=[p[0] for p in s];o=[p[1] for p in s]
    gaps=[b-a for a,b in zip(t,t[1:])]
    if min(gaps)<=0:raise ValueError('nonmonotonic reference samples')
    from bisect import bisect_left
    def relative(window):
        vals=[]
        for i,start in enumerate(t):
            j=bisect_left(t,start+window*NS,i+1)
            if j<len(t) and abs(t[j]-start-window*NS)<=2*NS:
                vals.append(abs(o[j]-o[i]))
        return summary(vals)
    return dict(count=len(s),span_s=(t[-1]-t[0])/NS,offset_span_ms=(max(o)-min(o))/1e6,
                max_gap_ms=max(gaps)/1e6,relative_60s_ms=relative(60),relative_300s_ms=relative(300))
def analyze(d):
    if d.get('format')!='astrotrack_phone_clock_v1' or d.get('clock')!='elapsedRealtimeNanos':raise ValueError('unsupported format')
    start,end=integer(d['start_mono_ns']),integer(d['end_mono_ns'])
    if not 0<=start<end or end-start>360*NS:raise ValueError('invalid session span')
    warnings=[];sources={};raw_sources={}
    for key in ('wall','gnss_api','network_api'):
        points=[];width=[];missing=0;invalid=0
        for row in d['clocks']:
            r=row.get(key)
            if not r or r.get('utc_ms') is None:missing+=1;continue
            try:
                a,b,u=integer(r['before_ns']),integer(r['after_ns']),integer(r['utc_ms'])
                if not start<=a<=b<=end or not (1_500_000_000_000<=u<=4_000_000_000_000):raise ValueError('invalid anchor')
                m=(a+b)//2
                if points and m<=points[-1][0]:raise ValueError('nonmonotonic anchor')
                points.append((m,u*1_000_000-m));width.append(b-a)
            except (KeyError,TypeError,ValueError):invalid+=1
        raw_sources[key]=points
        sources[key]=dict(**series(points),bracket=summary(width),missing=missing,invalid=invalid)
        if invalid:warnings.append(key+'_invalid')
    # Raw GNSS clock continuity segments, separate from callback delay.
    segments={};missing=0;bad=0;delay=[];unc=[];disc_changes=0;old=None;segment_index=0
    for r in d['gnss_clocks']:
        try:
            c=integer(r['discontinuity_count'])
            if old is not None and c!=old:
                disc_changes+=1;segment_index+=1
            old=c
            names=('time_ns','full_bias_ns','bias_ns','leap_seconds','clock_mono_ns')
            if any(r.get(k) is None for k in names):missing+=1;continue
            t,fb,leap,m,cb=[integer(r[k]) for k in ('time_ns','full_bias_ns','leap_seconds','clock_mono_ns','callback_mono_ns')]
            bias=number(r['bias_ns'])
            if not 0<=leap<=64 or not start<=cb<=end or not 0<m<=cb:raise ValueError('bad clock')
            u=GPS_EPOCH_NS+t-fb-round(bias)-leap*NS
            if not 1_500_000_000*NS<=u<=4_000_000_000*NS:raise ValueError('bad UTC')
            seg=segments.setdefault((segment_index,c),[])
            if seg and m<=seg[-1][0]:raise ValueError('nonmonotonic GNSS sample')
            terms=[r.get(k) for k in ('clock_mono_uncertainty_ns_1sigma','bias_uncertainty_ns_1sigma','time_uncertainty_ns_1sigma')]
            if all(v is not None for v in terms):
                vals=[number(v) for v in terms]
                if min(vals)<0:raise ValueError('negative uncertainty')
                unc.append(sum(vals)) # arithmetic sum of reported 1-sigma estimates, not a hard bound
            seg.append((m,u-m));delay.append(cb-m)
        except (KeyError,TypeError,ValueError,OverflowError):bad+=1
    sources['raw_gnss']=dict(segments=[dict(segment_index=k[0],discontinuity_count=k[1],**series(v)) for k,v in segments.items()],
                             missing=missing,invalid=bad,discontinuity_changes=disc_changes,callback_delay=summary(delay),
                             reported_sigma_sum=summary(unc))
    if disc_changes:warnings.append('gnss_clock_discontinuity')
    if bad:warnings.append('raw_gnss_invalid')
    # GPS-provider fix timestamps are diagnostic only. Mock fixes excluded.
    fixpoints=[];fixlate=[];badfix=0;mock=0
    for r in d['gps_fixes']:
        try:
            if r.get('mock') is not False:mock+=1;continue
            if r.get('provider')!='gps':raise ValueError('wrong provider')
            m,cb,u=[integer(r[k]) for k in ('fix_mono_ns','callback_mono_ns','fix_utc_ms')]
            if not start<=cb<=end or not 0<m<=cb or not 1_500_000_000_000<=u<=4_000_000_000_000:raise ValueError('bad fix')
            if fixpoints and m<=fixpoints[-1][0]:raise ValueError('nonmonotonic fix')
            fixpoints.append((m,u*1_000_000-m));fixlate.append(cb-m)
        except (KeyError,TypeError,ValueError):badfix+=1
    sources['gps_fix']=dict(**series(fixpoints),callback_delay=summary(fixlate),invalid=badfix,mock_or_unverified=mock)
    if mock or badfix:warnings.append('gps_fix_invalid_or_mock')
    raw_sources['gps_fix']=fixpoints
    # Readings from the same handset are cross-checks, not independent UTC truth.
    cross={}
    for key in ('wall','network_api','gps_fix'):
        diffs=[]
        for t,o in raw_sources[key]:
            if not raw_sources['gnss_api']:continue
            t2,o2=min(raw_sources['gnss_api'],key=lambda x:abs(x[0]-t))
            if abs(t2-t)<=2*NS:diffs.append(abs(o-o2))
        cross[key+'_vs_gnss_api']=summary(diffs)
    # Sensor arrival delay is not event timestamp accuracy.
    ev=[];lag=[];invalid=0
    for r in d['sensor_timing']:
        try:
            t,cb=integer(r['event_mono_ns']),integer(r['callback_mono_ns'])
            if not start<=cb<=end or not 0<t<=cb or r.get('nonmonotonic') is not False or (ev and t<=ev[-1]):raise ValueError('bad sensor')
            ev.append(t);lag.append(cb-t)
        except (KeyError,TypeError,ValueError):invalid+=1
    sensor=dict(count=len(ev),invalid=invalid,callback_delay=summary(lag),interval=summary([b-a for a,b in zip(ev,ev[1:])]))
    if invalid:warnings.append('sensor_invalid')
    if d.get('stop_reason')!='time_cap':warnings.append('not_full_duration')
    if not sources['raw_gnss']['segments']:warnings.append('no_complete_raw_gnss_clock')
    if sources['wall']['offset_span_ms'] is not None and sources['wall']['offset_span_ms']>10:warnings.append('wall_clock_changed_over_10ms')
    budgets=[dict(focal_mm=f,delta_60s_ms=1000*.15/(6000/36*f*7.292115e-5)*60/300) for f in (50,100,200,300,500)]
    return dict(scope='phone-only clock diagnostic; no independent UTC, no exposure edge or S52 timing witness',
                calibration_ready=False,duration_s=(end-start)/NS,stop_reason=d.get('stop_reason'),
                sources=sources,same_device_cross_checks=cross,sensor=sensor,warnings=warnings,near_axis_60s_to_300s_timing_budget=budgets)
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True,type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
    out=json.dumps(analyze(json.loads(a.input.read_text())),indent=2,ensure_ascii=False,allow_nan=False)+'\n'
    if a.output:a.output.write_text(out)
    else:print(out,end='')
if __name__=='__main__':main()
