import argparse,concurrent.futures,itertools,json,os,subprocess,sys,tempfile
from pathlib import Path
from astrotrack.survey_stress import VARIANTS,dual_gate
def main():
    p=argparse.ArgumentParser();p.add_argument('--images',type=Path,required=True);p.add_argument('--index',required=True);p.add_argument('--variants',nargs='+',choices=VARIANTS,default=VARIANTS);p.add_argument('--prefix',default='M2-28');a=p.parse_args()
    tasks=list(itertools.product(sorted(a.images.glob('dss-*.fits')),a.variants,('baseline','multi')))
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def worker(task):
            i,(path,v,m)=task;out=Path(td)/f'{i}.json'
            base=dict(file=path.name,variant=v,method=m,status='timeout')
            try:
                proc=subprocess.run([sys.executable,'-m','astrotrack.survey_stress','--image',str(path),'--index',a.index,'--variant',v,'--method',m,'--output',str(out)],env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=25)
                if proc.returncode==0:return json.loads(out.read_text())
                return dict(base,status='worker_error',error=proc.stderr.decode(errors='replace')[-500:])
            except subprocess.TimeoutExpired:return base
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(worker,enumerate(tasks)):
                rows.append(row);print(row['file'],row['variant'],row['method'],row['status'],flush=True)
    pairs=[]
    for f,v in itertools.product(sorted(set(r['file'] for r in rows)),a.variants):
        x=[r for r in rows if r['file']==f and r['variant']==v];gate,delta=dual_gate(*x)
        pairs.append(dict(file=f,variant=v,gate=gate,agreement_p90_px=delta,external_both_consistent=all(r['status']=='reference_consistent' for r in x)))
    for f in sorted(set(r['file'] for r in rows)):
        Path(f'results/{a.prefix}-{f[:5]}.json').write_text(json.dumps([r for r in rows if r['file']==f],separators=(',',':'),allow_nan=False)+'\n')
    summary=dict(cases=len(rows),status={k:sum(r['status']==k for r in rows) for k in sorted(set(r['status'] for r in rows))},pairs=pairs)
    Path(f'results/{a.prefix}.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(summary['status'],flush=True)
if __name__=='__main__':main()
