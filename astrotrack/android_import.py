"""Offline import of explicitly exported Android rotation-vector records.
Sensor accuracy/heading estimate is NOT a certified orientation bound.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from .time_bridge import ns,NS,ceil_rate
from .pose_record import quat

RAW_FORMAT='astrotrack_android_raw_v1'
CERT_KEYS=('event_uncertainty_ns','orientation_uncertainty_deg','declination_deg_east','declination_uncertainty_deg','rate_bound_ppm','utc_anchor_uncertainty_ns','angular_rate_bound_deg_s')

def numeric(v,low,high):
    if not isinstance(v,(int,float)) or isinstance(v,bool) or not math.isfinite(v) or not low<=v<=high:
        raise ValueError('invalid numeric value')
    return float(v)

def import_capture(raw,certificate=None):
    if raw.get('format')!=RAW_FORMAT or raw.get('clock')!='elapsedRealtimeNanos' or raw.get('sensor')!='TYPE_ROTATION_VECTOR':
        raise ValueError('unsupported raw format/clock/sensor')
    if raw.get('frame')!='phone_to_enu_magnetic' or raw.get('quaternion_order')!='wxyz':
        raise ValueError('wrong frame or quaternion order')
    sid=raw.get('session_id')
    if not isinstance(sid,str) or not sid:raise ValueError('missing session')
    if raw.get('stop_reason') not in ('user_stop','sample_cap','time_cap','activity_paused'):
        raise ValueError('capture did not complete normally')
    seq=raw.get('samples')
    if not isinstance(seq,list) or not 2<=len(seq)<=15000:raise ValueError('invalid sample count')
    times=[];latencies=[];unreliable=0
    for s in seq:
        t=ns(s['sensor_mono_ns']);arrival=ns(s['callback_mono_ns'])
        if times and t<=times[-1]:raise ValueError('nonincreasing sensor timestamps')
        if arrival<t:raise ValueError('callback precedes sensor event')
        quat(s['quaternion_wxyz'])
        accuracy=s['sensor_accuracy']
        if type(accuracy)!=int or accuracy not in (-1,0,1,2,3):raise ValueError('invalid sensor accuracy')
        if accuracy<=0:unreliable+=1
        h=s.get('heading_accuracy_rad')
        if h is not None:numeric(h,0,math.pi)
        times.append(t);latencies.append(arrival-t)
    anchors=[];last=-1
    if not isinstance(raw.get('anchors'),list) or len(raw['anchors'])<2:raise ValueError('missing anchors')
    for a in raw['anchors']:
        lo,hi,u=map(ns,(a['mono_before_ns'],a['mono_after_ns'],a['utc_ns']))
        if not last<lo<=hi:raise ValueError('unordered anchors')
        last=hi
        anchors.append(dict(session_id=sid,mono_before_ns=str(lo),mono_after_ns=str(hi),utc_ns=str(u),utc_uncertainty_ns=None))
    gaps=np.diff(np.array(times,dtype=np.int64))
    wall_steps=[]
    for a,b in zip(anchors,anchors[1:]):
        ma=(int(a['mono_before_ns'])+int(a['mono_after_ns']))//2
        mb=(int(b['mono_before_ns'])+int(b['mono_after_ns']))//2
        wall_steps.append(abs(int(b['utc_ns'])-int(a['utc_ns'])-(mb-ma)))
    warnings=[]
    if gaps.max()>200_000_000:warnings.append('pose_gap_over_200ms')
    if unreliable:warnings.append('sensor_accuracy_unreliable')
    if max(wall_steps)>100_000_000:warnings.append('wall_clock_disagreement_unverified')
    summary=dict(sample_count=len(times),duration_s=(times[-1]-times[0])/NS,
                 sample_rate_hz=(len(times)-1)*NS/(times[-1]-times[0]),
                 max_gap_ms=float(gaps.max()/1e6),callback_latency_p95_ms=float(np.percentile(latencies,95)/1e6),
                 unreliable_samples=unreliable,warnings=warnings)
    result=dict(status='structurally_valid',summary=summary,actual_camera_verified=False,certificate_status='missing',calibration_ready=False)
    if certificate is None:return result
    if not isinstance(certificate,dict) or certificate.get('session_id')!=sid or not isinstance(certificate.get('independent_provenance'),str) or not certificate['independent_provenance'].strip():
        raise ValueError('certificate must identify same session and independent provenance')
    if any(k not in certificate or certificate[k] is None for k in CERT_KEYS):raise ValueError('incomplete certificate')
    c=certificate
    e=ns(c['event_uncertainty_ns']);u=ns(c['utc_anchor_uncertainty_ns'])
    ori=numeric(c['orientation_uncertainty_deg'],0,180);dec=numeric(c['declination_deg_east'],-180,180)
    de=numeric(c['declination_uncertainty_deg'],0,180);rate=numeric(c['angular_rate_bound_deg_s'],0,1000)
    ceil_rate(0,c['rate_bound_ppm'])
    if warnings:
        result['certificate_status']='declared_but_capture_warned'
        return result
    for a in anchors:a['utc_uncertainty_ns']=str(u)
    samples=[dict(session_id=sid,mono_ns=s['sensor_mono_ns'],event_uncertainty_ns=str(e),
                  quaternion_wxyz=s['quaternion_wxyz'],frame='phone_to_enu',north_mode='magnetic_uncorrected',
                  orientation_uncertainty_deg=ori,declination_deg_east=dec,declination_uncertainty_deg=de) for s in seq]
    result.update(certificate_status='externally_declared_not_independently_verified',
                  clock_record=dict(schema_version=1,clock='elapsedRealtimeNanos',utc_scale='UTC_POSIX',session_id=sid,
                                    rate_bound_ppm=c['rate_bound_ppm'],anchors=anchors),
                  pose_samples=samples,angular_rate_bound_deg_s=rate,
                  next_required='independent_star_reference_and_pose_record_validation')
    return result

def sample_capture(seed=0,kind='normal'):
    rng=np.random.default_rng(seed);sid='synthetic-raw-session';base=1_800_000_000*NS
    samples=[]
    for i in range(100):
        t=NS+i*20_000_000+(500_000_000 if kind=='gap' and i>=50 else 0)
        a=np.radians(.1*i)/2
        samples.append(dict(sensor_mono_ns=str(t),callback_mono_ns=str(t+int(rng.integers(1_000_000,6_000_001))),
                            quaternion_wxyz=[float(np.cos(a)),0,0,float(np.sin(a))],
                            sensor_accuracy=0 if kind=='unreliable' and i==20 else 3,heading_accuracy_rad=.1))
    anchors=[dict(mono_before_ns=str(t-100_000),mono_after_ns=str(t+100_000),utc_ns=str(base+t+(NS if kind=='wall_jump' and t==4*NS else 0))) for t in (NS//2,4*NS)]
    raw=dict(format=RAW_FORMAT,session_id=sid,clock='elapsedRealtimeNanos',sensor='TYPE_ROTATION_VECTOR',frame='phone_to_enu_magnetic',
             quaternion_order='wxyz',stop_reason='user_stop',anchors=anchors,samples=samples)
    if kind=='duplicate':samples[1]['sensor_mono_ns']=samples[0]['sensor_mono_ns']
    if kind=='bad_quat':samples[0]['quaternion_wxyz']=[2,0,0,0]
    if kind=='early_callback':samples[0]['callback_mono_ns']='0'
    if kind=='wrong_frame':raw['frame']='phone_to_enu_true'
    if kind=='interrupted':raw['stop_reason']='error'
    return raw

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--certificate',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    try:r=import_capture(json.loads(a.input.read_text()),json.loads(a.certificate.read_text()) if a.certificate else None)
    except (ValueError,TypeError,KeyError,AttributeError) as e:p.error(str(e))
    if a.output:a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in r.items() if k!='pose_samples'},indent=2))
if __name__=='__main__':main()
