import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.optimized_planner import evaluate,LIMITS
def main():
    rows=[]
    for f,d,r,s in ((24,0,.5,15),(24,30,.25,60),(24,75,.5,30),(500,30,.5,5)):
        cases=[]
        for a,b,c,z in itertools.product((-1,1),repeat=4):
            cases.append(dict(geometry_signs=[a,b,c],timing_execution_sign=z,**evaluate(d,f,s,r,sign=z,geometry_signs=(a,b,c),dt=.25,ntrain=9,ncheck=18)))
        worst={k:max(x[k] for x in cases) for k in LIMITS}
        rows.append(dict(focal=f,dec=d,roi=r,seconds=s,worst=worst,passes=all(worst[k]<=v for k,v in LIMITS.items()),cases=cases))
    pathlib.Path('results/M2-26-stress.json').write_text(json.dumps(rows,separators=(',',':'),allow_nan=False)+'\n')
    print([(r['focal'],r['dec'],r['roi'],r['seconds'],r['passes'],r['worst']) for r in rows])
if __name__=='__main__':main()
