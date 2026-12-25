"""Offline exposure candidate planner, with no camera commands or device limits.
All results are hypothesis-dependent sampled optical estimates.
"""
import argparse,json,math,itertools
from pathlib import Path
from .joint_budget import evaluate,PROFILES

DEFAULT_DURATIONS=(2,5,8,10,13,15,20,25,30,40,45,60,90,120)
DEFAULT_BUDGET={'model':.5,'timing':.15,'execution':.35,'joint':1.}
DEFAULT_IMAGE={'median':1.,'p90':2.}
METRICS={'model':'model_max_px','timing':'timing_max_px','execution':'execution_max_px',
         'joint':'sum_center_max_upper_px','median':'joint_center_median_upper_px',
         'p90':'joint_center_p90_upper_px','corner':'joint_corner_max_upper_px'}

def finite_range(x,lo,hi,name):
    if not math.isfinite(x) or not lo<=x<=hi:raise ValueError(f'{name} must be in [{lo},{hi}]')

def plan(dec,focal,portrait=False,profile='low',durations=DEFAULT_DURATIONS,
         budget=None,image_limits=None,dec_span=0.,signed_uncertainty=False):
    finite_range(dec,-90,90,'declination')
    finite_range(focal,14,50,'focal length (model scope)')
    finite_range(dec_span,0,10,'sampled declination half-span')
    if profile not in PROFILES:raise ValueError('unknown hypothetical profile')
    durations=sorted(set(float(t) for t in durations))
    if not durations or len(durations)>60:raise ValueError('1–60 unique candidate durations required')
    for t in durations:finite_range(t,1,120,'candidate exposure seconds')
    budget=dict(DEFAULT_BUDGET if budget is None else budget)
    image_limits=dict(DEFAULT_IMAGE if image_limits is None else image_limits)
    for limits,keys in ((budget,DEFAULT_BUDGET),(image_limits,DEFAULT_IMAGE)):
        if limits.keys()!=keys.keys():raise ValueError('complete limit set required')
        for k,v in limits.items():finite_range(v,0,100,k+' limit')
    # Only sampled sky points, not an interval guarantee.
    declinations=sorted(set((max(-90,dec-dec_span),dec,min(90,dec+dec_span))))
    # Include the original positive/clipped baseline as one comparison so
    # added sampled scenarios can never loosen the existing screen.
    modes=[None]+(list(itertools.product((-1,1),repeat=3)) if signed_uncertainty and profile!='ideal' else [])
    rows=[]
    for sec in durations:
        # Evaluate both resolutions and every requested sky sample.
        # Do not assume monotonicity or interpolate between candidates.
        records=[]
        for d,mode in itertools.product(declinations,modes):
            for step in (.1,.05):
                x=evaluate(d,focal,sec,portrait,profile,dt=step) if mode is None else evaluate(d,focal,sec,portrait,profile,dt=step,geometry_signs=mode)
                records.append((x,{'declination_deg':d,'geometry_signs':mode,'dt_s':step}))
        a=[x for x,_ in records]
        worst={k:max(x[v] for x in a) for k,v in METRICS.items()}
        sources={k:max(records,key=lambda s:s[0][v])[1] for k,v in METRICS.items()}
        blockers=[k for k,lim in budget.items() if worst[k]>lim]
        appearance=[k for k,lim in image_limits.items() if worst[k]>lim]
        delta=max(abs(a[i][v]-a[i+1][v]) for i in range(0,len(a),2) for v in METRICS.values())
        rows.append(dict(seconds=sec,**{k+'_px':v for k,v in worst.items()},
                         sample_refinement_max_delta_px=delta,worst_case_sources=sources,strict_pass=not blockers,
                         image_screen_pass=not appearance,strict_blockers=blockers,image_blockers=appearance))
    strict=[r['seconds'] for r in rows if r['strict_pass']]
    visual=[r['seconds'] for r in rows if r['image_screen_pass']]
    return dict(schema_version=2,scope='sampled_offline_hypothesis_only',declination_deg=dec,
                tested_declinations_deg=declinations,focal_mm=focal,portrait=portrait,
                profile=profile,profile_assumptions=PROFILES[profile],signed_uncertainty=signed_uncertainty,geometry_variant_count=len(modes),budget_px=budget,
                image_limits_px=image_limits,tested_candidates_s=durations,
                largest_strict_passing_tested_s=max(strict) if strict else None,
                largest_image_passing_tested_s=max(visual) if visual else None,
                strict_passing_candidates_s=strict,image_passing_candidates_s=visual,
                polar_clamp_caveat=any(abs(d)==90 for d in declinations) and profile!='ideal',
                real_camera_maximum_s=None,actual_camera_verified=False,
                candidates=rows)

def show(result):
    print('离线曝光候选；不代表真实相机可用时长。')
    print('赤纬采样:',result['tested_declinations_deg'],'焦距:',result['focal_mm'],'mm','误差档:',result['profile'])
    print('秒 | 模型 | 时序 | 执行 | 联合保守和 | 中位 | P90 | 严格 | 图像初筛 | 超预算项')
    for r in result['candidates']:
        print(f"{r['seconds']:g} | "+' | '.join(f"{r[k+'_px']:.3f}" for k in ('model','timing','execution','joint','median','p90'))+
              f" | {'通过' if r['strict_pass'] else '未过'} | {'通过' if r['image_screen_pass'] else '未过'} | "+(','.join(r['strict_blockers']) or '无'))
    print('几何误差变体数:',result['geometry_variant_count'])
    print('最长严格通过的已测候选(s):',result['largest_strict_passing_tested_s'])
    print('最长图像初筛通过的已测候选(s):',result['largest_image_passing_tested_s'])
    if result['polar_clamp_caveat']:print('注意：精确极点的赤纬偏差夹值不代表邻近天区。')
    print('实际相机行程、光学、同步和曝光控制能力仍待验证。')

def main():
    p=argparse.ArgumentParser(description='AstroTrack offline sampled exposure planner')
    p.add_argument('--dec',type=float,required=True,help='celestial declination degrees, not altitude')
    p.add_argument('--focal',type=float,required=True)
    p.add_argument('--portrait',action='store_true')
    p.add_argument('--profile',choices=PROFILES,default='low')
    p.add_argument('--durations',type=float,nargs='+',default=DEFAULT_DURATIONS)
    p.add_argument('--dec-span',type=float,default=0.)
    p.add_argument('--signed-uncertainty',action='store_true',help='sample all 8 signed geometry error corners plus baseline')
    for k,v in DEFAULT_BUDGET.items():p.add_argument('--'+k+'-budget',type=float,default=v)
    for k,v in DEFAULT_IMAGE.items():p.add_argument('--'+k+'-limit',type=float,default=v)
    p.add_argument('--json',type=Path,help='save complete machine-readable result')
    a=p.parse_args()
    try:
        r=plan(a.dec,a.focal,a.portrait,a.profile,a.durations,
                {k:getattr(a,k+'_budget') for k in DEFAULT_BUDGET},
                {k:getattr(a,k+'_limit') for k in DEFAULT_IMAGE},a.dec_span,a.signed_uncertainty)
    except ValueError as e:p.error(str(e))
    show(r)
    if a.json:
        a.json.parent.mkdir(parents=True,exist_ok=True)
        a.json.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
