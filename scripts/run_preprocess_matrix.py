"""Historical timed-out negatives and held-out curved backgrounds."""
import argparse,concurrent.futures,json,os,subprocess,sys,tempfile
from pathlib import Path

def cases():
    for f in range(3):
        for fo in (200,500):
            old=2000+100*f+10*(fo==500);fresh=3000+100*f+10*(fo==500)
            yield (f,fo,'blank',old,'historical')
            yield (f,fo,'blank',fresh,'curved')
            yield (f,fo,'clean',fresh,'curved')
            yield (f,fo,'combined',fresh,'curved')
            yield (f,fo,'clean',fresh,'none')

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-13.json'));a=p.parse_args()
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def run(args):
            i,(f,fo,q,s,k)=args;out=Path(td)/f'{i}.json'
            base=dict(field=f,focal_mm=fo,profile=q,seed=s,kind=k,status='timeout',route=None)
            cmd=[sys.executable,'-m','astrotrack.preprocess_benchmark','--fields-dir',a.fields_dir,'--index-dir',a.index_dir,'--case',str(f),str(fo),q,str(s),k,'--output',str(out)]
            try:
                proc=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=25)
                if proc.returncode==0:return json.loads(out.read_text())
                base['status']='worker_error';base['error']=proc.stderr.decode(errors='replace')[-800:]
            except subprocess.TimeoutExpired:pass
            if out.exists():
                partial=json.loads(out.read_text());partial['status']=base['status'];return partial
            return base
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(run,enumerate(cases())):
                rows.append(row);print(row['field'],row['focal_mm'],row['profile'],row['kind'],row.get('before_detected'),row.get('after_detected'),row['route'],row['status'],flush=True)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
