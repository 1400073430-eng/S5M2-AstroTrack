"""Offline equal-subexposure cadence and noise model. No device I/O."""
import math
from scipy.stats import binom

SHUTTER_MAX_S={'electronic':60.,'mechanical':1800.,'efc':1800.}
# Stock documented shutter limits; not confirmed tracking or automation support.

def finite(v,lo,hi,name):
    if isinstance(v,bool) or not isinstance(v,(float,int)) or not math.isfinite(v) or not lo<=v<=hi:raise ValueError(name)
    return float(v)

def stock_screen(t,shutter,trigger,noise_reduction):
    if shutter not in SHUTTER_MAX_S or trigger not in ('timelapse','manual','bulb_candidate'):raise ValueError('invalid mode')
    if noise_reduction and shutter=='electronic':return 'electronic_nr_not_modelled'
    if t>SHUTTER_MAX_S[shutter]:return 'shutter_limit'
    if t>60 and trigger!='bulb_candidate':return 'bulb_trigger_required'
    if trigger=='bulb_candidate' and t<=60:return 'ordinary_exposure_requires_explicit_mode'
    return None

def schedule(t,wall_s,gap_s,nr_ratio,storage_frames):
    # Last frame's NR must finish before wall-clock deadline; no need for
    # a trailing inter-frame gap after last capture.
    n=min(storage_frames,int(math.floor((wall_s+gap_s+1e-9)/(t*(1+nr_ratio)+gap_s))))
    return n, n*t*(1+nr_ratio)+max(0,n-1)*gap_s

def snr(n,t,source,sky,dark,read,nr_ratio):
    if n<=0:return 0.
    # Source/sky/dark aggregate into one photometric aperture. For explicit
    # independent dark subtraction assumption add one dark/read variance;
    # real camera NR behavior, spatial correlations are NOT known.
    variance=(source+sky+dark)*t+read**2
    if nr_ratio>0:variance+=dark*t/nr_ratio+read**2/nr_ratio**2
    return source*t*math.sqrt(n/variance) if variance>0 else 0.

def optimize(candidates,*,wall_s,shutter='efc',trigger='timelapse',nr_ratio=0.,gap_s=2.,accept_probability=.85,
             lower_confidence=.9,burst_loss_frames=0,source_rate=2.,sky_rate=20.,dark_rate=.2,read_noise=8.,
             storage_frames=10000,min_good_frames=5,quality='strict',roi_fraction=.5):
    wall_s=finite(wall_s,1,86400,'wall');gap_s=finite(gap_s,0,120,'gap');nr_ratio=finite(nr_ratio,0,5,'nr')
    if 0<nr_ratio<.01:raise ValueError('NR duration ratio too small')
    p=finite(accept_probability,0,1,'acceptance');confidence=finite(lower_confidence,.5,.999,'confidence')
    for n,k in ((storage_frames,'storage'),(burst_loss_frames,'burst'),(min_good_frames,'min_frames')):
        if type(n) is not int or n<0 or n>100000:raise ValueError(k)
    if min_good_frames<3:raise ValueError('need >=3 frames')
    if quality not in ('strict','appearance'):raise ValueError('unknown quality')
    roi=finite(roi_fraction,.1,1.,'roi')
    source,sky,dark,read=[finite(x,0,1e6,k) for x,k in zip((source_rate,sky_rate,dark_rate,read_noise),('source','sky','dark','read'))]
    if source<=0:raise ValueError('positive source rate required')
    rows=[];seen=set()
    for c in candidates:
        t=finite(c['seconds'],1,300,'duration')
        if t in seen:raise ValueError('duplicate candidate duration')
        seen.add(t)
        # Existing optical evidence must be explicit. Qualifying ROI cannot
        # be silently swapped for a smaller crop or an interpolated time.
        if float(c.get('roi',roi))!=roi:raise ValueError('ROI mismatch')
        strict=c.get('strict_pass') is True
        image_ok=(isinstance(c.get('summed_median_px'),(int,float)) and isinstance(c.get('summed_p90_px'),(int,float))
                  and c['summed_median_px']<=1 and c['summed_p90_px']<=2)
        qok=strict if quality=='strict' else image_ok
        if not qok:rows.append(dict(seconds=t,status='optical_gate_reject'));continue
        reason=stock_screen(t,shutter,trigger,nr_ratio>0)
        if reason:rows.append(dict(seconds=t,status=reason));continue
        n,elapsed=schedule(t,wall_s,gap_s,nr_ratio,storage_frames)
        # Quantile lower count P(X>=k) >= confidence, conditional on IID p;
        # burst loss is a separate user-selected independent stress.
        if p==0 or n==0:k=0
        elif p==1:k=n
        else:k=int(binom.ppf(1-confidence,n,p))
        k=max(0,k-burst_loss_frames)
        mean=max(0.,n*p-burst_loss_frames)
        row=dict(seconds=t,status='candidate' if k>=min_good_frames else 'insufficient_good_frames',
                 attempted=n,elapsed_s=elapsed,accepted_mean=mean,accepted_lower=k,
                 total_integration_mean_s=mean*t,total_integration_lower_s=k*t,
                 lower_snr=snr(k,t,source,sky,dark,read,nr_ratio),
                 expected_count_snr=snr(mean,t,source,sky,dark,read,nr_ratio),
                 raw_storage_frames=n,exposure_duty_cycle=n*t/elapsed if elapsed else 0.,
                 actual_camera_verified=False)
        rows.append(row)
    admissible=[r for r in rows if r['status']=='candidate']
    longest=max(admissible,key=lambda r:r['seconds'],default=None)
    best=max(admissible,key=lambda r:(r['lower_snr'],r['seconds']),default=None)
    # Pareto cases retain user's preference for longer subframes, independent
    # of optimizing conditional lower-bound SNR.
    pareto=[r for r in admissible if not any(s['seconds']>=r['seconds'] and s['lower_snr']>=r['lower_snr'] and (s['seconds']>r['seconds'] or s['lower_snr']>r['lower_snr']) for s in admissible)]
    return dict(scope='conditional_iid_noise_count_and_sampled_optics_only',wall_s=wall_s,shutter=shutter,trigger=trigger,quality=quality,roi_fraction=roi,
      assumptions=dict(gap_s=gap_s,nr_ratio=nr_ratio,acceptance=p,confidence=confidence,burst_loss_frames=burst_loss_frames,source_rate=source,sky_rate=sky,dark_rate=dark,read_noise=read,storage_frames=storage_frames,min_good_frames=min_good_frames),
      longest_sharp_candidate=longest,best_lower_snr_candidate=best,pareto=pareto,
      actual_camera_verified=False,range_status='unknown',sky_coverage_status='unknown',automatic_trigger_verified=False,candidates=rows)

def main():
    import argparse,json
    from pathlib import Path
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True,help='JSON list of same-ROI sampled optical candidates')
    p.add_argument('--wall',type=float,default=1800);p.add_argument('--shutter',choices=SHUTTER_MAX_S,default='efc')
    p.add_argument('--trigger',choices=('timelapse','manual','bulb_candidate'),default='timelapse')
    p.add_argument('--roi',type=float,default=.5);p.add_argument('--nr-ratio',type=float,default=0.);p.add_argument('--gap',type=float,default=2.)
    p.add_argument('--acceptance',type=float,default=.85);p.add_argument('--sky',type=float,default=20.);p.add_argument('--read-noise',type=float,default=8.)
    p.add_argument('--quality',choices=('strict','appearance'),default='strict');a=p.parse_args()
    d=json.loads(a.input.read_text());r=optimize(d,wall_s=a.wall,shutter=a.shutter,trigger=a.trigger,roi_fraction=a.roi,nr_ratio=a.nr_ratio,gap_s=a.gap,accept_probability=a.acceptance,sky_rate=a.sky,read_noise=a.read_noise,quality=a.quality)
    print(json.dumps(r,indent=2,allow_nan=False))
if __name__=='__main__':main()
