import concurrent.futures,itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.pentax_benchmark import compare
def run(a):return compare(*a)
def main():
    args=list(itertools.product((24,50,100,200),(0,45,90),(.25,.5,1.)))
    rows=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        for a,r in zip(args,pool.map(run,args)):
            rows.append(r)
            print(a,r['pentax_reference_s'],r['strict_longest_s'],r['appearance_longest_s'],r['target_strict_pass'],flush=True)
    summary=[{k:v for k,v in r.items() if k!='candidates'} for r in rows]
    output=dict(scope='sampled model only, no vendor quality equivalence',plans=len(rows),candidates=sum(len(r['candidates']) for r in rows),
      strict_target_passes=sum(r['target_strict_pass'] for r in rows),appearance_target_passes=sum(r['target_appearance_screen'] for r in rows),
      ideal_strict_passes=sum(r['ideal_target']['strict_pass'] for r in rows),lower_gt1=sum(r['target']['geometry_lower_px']>1 for r in rows),summary=summary)
    pathlib.Path('results/M2-29.json').write_text(json.dumps(output,separators=(',',':'),allow_nan=False)+'\n')
    for f in (24,50,100,200):
        records=[dict(dec=r['dec_deg'],roi=r['roi_fraction'],**x) for r in rows if r['focal_mm']==f for x in r['candidates']]
        columns=list(records[0]);pathlib.Path(f'results/M2-29-{f}.json').write_text(json.dumps(dict(columns=columns,rows=[[x[k] for k in columns] for x in records]),separators=(',',':'),allow_nan=False)+'\n')
    print({k:v for k,v in output.items() if k!='summary'},flush=True)
if __name__=='__main__':main()
