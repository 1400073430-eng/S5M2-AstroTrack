"""M2-29: compare public K-1 timing guide to sampled optical hypothesis.
No claim of comparable vendor image quality criteria or hardware execution.
"""
import math
from .optimized_planner import evaluate,recommend
# Reported approximate K-1 values; only these declinations/groups are official.
K1={0:{50:300,100:170,200:80},45:{50:300,100:280,200:140},90:{50:300,100:300,200:300}}
def target(focal,dec):
    if dec not in K1 or not 14<=focal<=200: return None
    group=50 if focal<=50 else focal
    return K1[dec].get(group)
def compare(focal,dec,roi,*,refine=True):
    sec=target(focal,dec)
    if sec is None:raise ValueError('no published exact group reference')
    # The exact guide value is tested, not rounded to a convenient interval.
    durations=sorted(set([x for x in (1,2,5,10,15,30,60,120,180,240,300) if x<=sec]+[sec]))
    r=recommend(dec,focal,roi,durations,refine=refine)
    b=next(x for x in r['candidates'] if x['seconds']==sec)
    # Visual metrology screen is weaker than strict G1; do not call it proof
    # of sharp stars. Use conservative summed bounds and same sampled ROI.
    visual=[x['seconds'] for x in r['candidates'] if x['summed_median_px']<=1 and x['summed_p90_px']<=2]
    ideal=evaluate(dec,focal,sec,roi,profile='ideal',scan_ms=0,dt=.25,ntrain=9,ncheck=18)
    return dict(focal_mm=focal,dec_deg=dec,roi_fraction=roi,pentax_reference_s=sec,
      strict_longest_s=r['largest_strict_sample_s'],appearance_longest_s=max(visual,default=None),
      target_strict_pass=b['strict_pass'],target_appearance_screen=b['summed_median_px']<=1 and b['summed_p90_px']<=2,
      target=b,ideal_target=ideal,range_status='unknown',actual_camera_verified=False,
      candidates=r['candidates'])
