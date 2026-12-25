"""Re-run historical cases after one-based solver contract correction.

Historical JSON is immutable; only compact paired metrics go into M2-15.
"""
import argparse,concurrent.futures,json,os,subprocess,sys,tempfile
from pathlib import Path

def choose(n,r):
    if n==9:return r['index_mode']=='expanded' and r['kind']=='normal'
    if n==10:return r['focal_mm']==500 and r['profile'] in ('clean','combined','trail12')
    if n==11:return (r['field']==1 and r['profile']=='combined') or r['profile']=='trail12'
    return True

def config(n,r,a):
    common=['--fields-dir',a.fields_dir,'--index-dir',a.index_dir]
    if n==9:
        seed=100*r['field']+10*(r['focal_mm']==500)+('normal','missing','distractors').index(r['kind'])
        return 'astrotrack.deep_plate',common+['--case',*map(str,(r['field'],r['focal_mm'],r['depth'],r['index_mode'],r['kind'],seed))],15
    if n==10:return 'astrotrack.plate_quality',common+['--case',*map(str,(r['field'],r['focal_mm'],r['profile'],r['seed']))],15
    if n==11:return 'astrotrack.quality_compare',common+['--case',*map(str,(r['field'],r['focal_mm'],r['profile'],r['seed'],r['method']))],20
    if n==12:return 'astrotrack.plate_gate_benchmark',common+['--case',*map(str,(r['field'],r['focal_mm'],r['profile'],r['seed']))],25
    if n==13:return 'astrotrack.preprocess_benchmark',common+['--case',*map(str,(r['field'],r['focal_mm'],r['profile'],r['seed'],r['kind']))],25
    return 'astrotrack.real_fits',['--image',str(Path(a.images_dir)/r['file']),'--method',r['method'],'--scale','12','--index-dir',a.index_dir],25

def compact(r):
    if 'reference_metrics' in r and r['reference_metrics']:
        d=dict(status=r['status'],center_arcsec=r['reference_metrics']['center_arcsec'],pixel_p90=r['reference_metrics']['pixel_p90'])
    else:
        d=dict(status=r['status'],center_arcsec=r.get('center_error_arcsec'),pixel_p90=r.get('pixel_residual_p90'))
    if 'route' in r:d['route']=r['route']
    for k in ('detected','refined_matches','solver_input_origin'):
        if k in r:d[k]=r[k]
    return d

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True);p.add_argument('--images-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-15.json'));a=p.parse_args()
    cases=[(n,i,r) for n in range(9,15) for i,r in enumerate(json.loads(Path(f'results/M2-{n:02}.json').read_text())['rows']) if choose(n,r)]
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def run(x):
            n,i,r=x;out=Path(td)/f'{n}-{i}.json';mod,args,timeout=config(n,r,a)
            cmd=[sys.executable,'-m',mod,*args,'--output',str(out)]
            new={'status':'timeout'}
            try:
                proc=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=timeout)
                if proc.returncode==0:
                    new=json.loads(out.read_text())
                    if n==9:new=new['row']
                else:new={'status':'worker_error','error':proc.stderr.decode(errors='replace')[-600:]}
            except subprocess.TimeoutExpired:pass
            factors={k:r[k] for k in ('field','focal_mm','depth','index_mode','kind','profile','seed','method','file') if k in r}
            return dict(stage=n,old_row=i,factors=factors,before=compact(r),after=compact(new))
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            jobs=[pool.submit(run,x) for x in cases]
            for j in concurrent.futures.as_completed(jobs):
                row=j.result();rows.append(row);print(row['stage'],row['old_row'],row['before']['status'],row['after']['status'],flush=True)
    rows.sort(key=lambda r:(r['stage'],r['old_row']))
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text('{"rows":[\n'+',\n'.join(json.dumps(r,allow_nan=False,separators=(',',':')) for r in rows)+'\n]}\n')
if __name__=='__main__':main()
