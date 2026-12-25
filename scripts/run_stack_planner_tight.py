"""Separate tighter hypothetical optical profile; no mixing across profiles."""
import json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.optimized_planner import evaluate,LIMITS
from astrotrack.pentax_benchmark import target
from astrotrack.stack_planner import optimize
from scripts.run_pentax_tight import TIGHT
def main():
    rows=[]
    for f,d in ((200,0),(200,45),(24,90),(100,90)):
        sec=target(f,d);cs=[]
        for t in sorted(set([15,30,60,sec])):
            vv=[evaluate(d,f,t,.5,sign=s,error_profile=TIGHT,dt=.25,ntrain=9,ncheck=18) for s in (-1,1)]
            a={k:max(x[k] for x in vv) for k in vv[0] if k not in ('strict_pass','actual_camera_verified')}
            cs.append(dict(seconds=t,roi=.5,**a,strict_pass=all(a[k]<=v for k,v in LIMITS.items())))
        plans=[optimize(cs,wall_s=wall,shutter='efc',trigger=tr,nr_ratio=nr,accept_probability=.85,roi_fraction=.5) for wall in (1800,3600) for tr in ('timelapse','bulb_candidate') for nr in (0.,1.)]
        rows.append(dict(focal=f,dec=d,pentax_target_s=sec,quality_profile=TIGHT,optical=cs,plans=plans))
    for r in rows:
        pathlib.Path(f'results/M2-31-tight-{r["focal"]}-{r["dec"]}.json').write_text(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    for r in rows:print(r['focal'],r['dec'],[(p['wall_s'],p['trigger'],p['assumptions']['nr_ratio'],p['best_lower_snr_candidate']['seconds'] if p['best_lower_snr_candidate'] else None,p['best_lower_snr_candidate']['total_integration_lower_s'] if p['best_lower_snr_candidate'] else None) for p in r['plans']],flush=True)
if __name__=='__main__':main()
