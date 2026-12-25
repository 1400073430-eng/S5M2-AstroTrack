import concurrent.futures,itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.optimized_planner import recommend
DURATIONS=(5,10,15,30,60,120)
def run(args):
    f,d,r,m=args
    result=recommend(d,f,r,DURATIONS,method=m)
    return result
def write_detail(rows):
    for f in sorted(set(r['focal_mm'] for r in rows)):
        entries=[]
        for r in rows:
            if r['focal_mm']!=f:continue
            for c in r['candidates']:
                entries.append(dict(dec=r['declination_deg'],roi=r['roi_fraction'],method=r['method'],**c))
        columns=list(entries[0])
        pathlib.Path(f'results/M2-26-{f}-detail.json').write_text(json.dumps(dict(columns=columns,rows=[[x[k] for k in columns] for x in entries]),separators=(',',':'),allow_nan=False)+'\n')
def main():
    base=list(itertools.product((14,24,50,100,200,500),(0,30,75,90),(.25,.5,1.),('midpoint_minimax',)))
    # All remaining historical focal lengths included at a specified reference sky/ROI.
    base += [(f,30,.5,'midpoint_minimax') for f in (20,35,85,135,300,400)]
    base += [(24,d,r,'midpoint_minimax') for d,r in itertools.product((15,60),(.25,.5,1.))]
    base += [(24,d,r,'midpoint_ls') for d,r in itertools.product((0,30,75,90),(.25,.5,1.))]
    rows=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        for a,r in zip(base,pool.map(run,base)):
            rows.append(r);print(a,r['largest_strict_sample_s'],flush=True)
    s=[]
    for r in rows:
        s.append({k:v for k,v in r.items() if k!='candidates'})
    out=dict(scope='signed sample model only',plans=len(rows),exposure_candidates=sum(len(r['candidates']) for r in rows),
       passed=sum(x['strict_pass'] for r in rows for x in r['candidates']),refined=sum(x['refined'] for r in rows for x in r['candidates']),summary=s)
    pathlib.Path('results/M2-26.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')
    write_detail(rows)
    print(json.dumps({k:v for k,v in out.items() if k!='summary'}))
if __name__=='__main__':main()
