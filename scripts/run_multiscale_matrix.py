"""Paired comparison, reuse two historical 500mm seeds plus unseen seeds."""
import argparse,concurrent.futures,json,os,subprocess,sys,tempfile
from pathlib import Path

def cases():
    for f in range(3):
        for fo in (200,500):
            for q in ('combined','clean','trail12','blank'):
                seeds=[1000+100*f+10*(fo==500)]
                if q=='combined':
                    seeds.append(seeds[0]+1)
                    if fo==500:seeds.extend([100*f+10,100*f+11])
                for s in seeds:
                    for method in ('baseline','multiscale'):
                        yield (f,fo,q,s,method)

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-11.json'));a=p.parse_args()
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def run(args):
            i,(f,fo,q,s,m)=args;out=Path(td)/f'{i}.json'
            fallback=dict(field=f,focal_mm=fo,profile=q,seed=s,method=m,catalog=None,detected=None,matched=None,centroid_p90_px=None,status='timeout',center_error_arcsec=None,pixel_residual_p90=None,refined_matches=0)
            cmd=[sys.executable,'-m','astrotrack.quality_compare','--fields-dir',a.fields_dir,'--index-dir',a.index_dir,'--case',str(f),str(fo),q,str(s),m,'--output',str(out)]
            try:
                proc=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=20)
                if proc.returncode==0:return json.loads(out.read_text())
                fallback['status']='worker_error';fallback['error']=proc.stderr.decode(errors='replace')[-600:]
            except subprocess.TimeoutExpired:pass
            if out.exists():
                partial=json.loads(out.read_text())
                partial['status']=fallback['status'];return partial
            return fallback
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(run,enumerate(cases())):
                rows.append(row);print(row['field'],row['focal_mm'],row['profile'],row['seed'],row['method'],row['detected'],row['status'],flush=True)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
