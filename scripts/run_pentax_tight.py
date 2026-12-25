import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.optimized_planner import evaluate,LIMITS
from astrotrack.pentax_benchmark import target
# Explicit stronger hypothetical calibration, not measured values.
TIGHT=dict(dec_error=.01,focal_error=.0001,roll_error=.01,delay=.001,clock_rate=.00003,jitter=.0001,drift=.01,osc=.005)
def main():
    rows=[]
    for f,d,roi in itertools.product((24,50,100,200),(0,45,90),(.5,1.)):
        sec=target(f,d)
        vals=[evaluate(d,f,sec,roi,sign=s,error_profile=TIGHT,dt=.25,ntrain=9,ncheck=18) for s in (-1,1)]
        v={k:max(x[k] for x in vals) for k in vals[0] if k not in ('strict_pass','actual_camera_verified')}
        rows.append(dict(focal=f,dec=d,roi=roi,seconds=sec,**v,strict_pass=all(v[k]<=l for k,l in LIMITS.items()),appearance=v['summed_median_px']<=1 and v['summed_p90_px']<=2))
    pathlib.Path('results/M2-29-tight.json').write_text(json.dumps(dict(profile=TIGHT,rows=rows),separators=(',',':'),allow_nan=False)+'\n')
    print(len(rows),sum(x['strict_pass'] for x in rows),sum(x['appearance'] for x in rows))
if __name__=='__main__':main()
