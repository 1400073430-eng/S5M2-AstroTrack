import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.rigid_limit import evaluate
def main():
    rows=[evaluate(f,d,s,r) for f,d,s,r in itertools.product((20,24,100),(0,15,30,60,75,90),(30,60,120),(.25,.5,.75,1.))]
    methods=tuple(rows[0]['methods'])
    checks=[]
    for d,r in itertools.product((0,30,75,90),(.25,.5,1.)):
        a=evaluate(24,d,60,r);b=evaluate(24,d,60,r,dt=.25,ntrain=13,ncheck=25)
        checks.append(dict(dec=d,roi=r,lower_delta=abs(a['geometry_lower_px']-b['geometry_lower_px']),
            methods={m:abs(a['methods'][m]['center_sample_bound_px']-b['methods'][m]['center_sample_bound_px']) for m in methods}))
    summary=dict(scope='ideal rigid image plane only',cases=len(rows),lower_half_px_reject=sum(r['lower_prohibits_half_px'] for r in rows),
                 lower_one_px_reject=sum(r['lower_prohibits_one_px'] for r in rows),
                 methods={m:sum(r['methods'][m]['geometry_pass'] for r in rows) for m in methods},refinements=checks,
                 target_24_60=[r for r in rows if r['focal']==24 and r['seconds']==60 and r['roi_fraction'] in (.25,.5)])
    # Multiple files avoid oversized single Git blob tool returns.
    for f in (20,24,100):
        for frac in (.25,.5,.75,1.):
            p=pathlib.Path(f'results/M2-25-{f}-{int(frac*100)}.json')
            p.write_text(json.dumps([r for r in rows if r['focal']==f and r['roi_fraction']==frac],separators=(',',':'),allow_nan=False)+'\n')
    pathlib.Path('results/M2-25.json').write_text(json.dumps(summary,separators=(',',':'),allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='target_24_60'},indent=2))
if __name__=='__main__':main()
