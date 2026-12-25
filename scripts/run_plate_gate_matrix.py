"""Fixed gate, fresh seeds and two historical failure rows."""
import argparse,concurrent.futures,json,os,subprocess,sys,tempfile
from pathlib import Path

def cases():
    for f in range(3):
        for fo in (200,500):
            for q in ('clean','trail12','combined','blank','hot_gradient'):
                seed=2000+100*f+10*(fo==500)
                for s in ([seed,seed+1] if q=='combined' else [seed]):
                    yield (f,fo,q,s)
    yield (1,500,'combined',110)
    yield (1,500,'combined',111)

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-12.json'));a=p.parse_args()
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def run(args):
            i,(f,fo,q,s)=args;out=Path(td)/f'{i}.json'
            fallback=dict(field=f,focal_mm=fo,profile=q,seed=s,status='timeout',route=None,grid_max_px=None,baseline=None,multiscale=None,certificate=None,center_error_arcsec=None,pixel_residual_p90=None)
            cmd=[sys.executable,'-m','astrotrack.plate_gate_benchmark','--fields-dir',a.fields_dir,'--index-dir',a.index_dir,'--case',str(f),str(fo),q,str(s),'--output',str(out)]
            try:
                proc=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=25)
                if proc.returncode==0:return json.loads(out.read_text())
                fallback['status']='worker_error';fallback['error']=proc.stderr.decode(errors='replace')[-800:]
            except subprocess.TimeoutExpired:pass
            return fallback
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(run,enumerate(cases())):
                rows.append(row);print(row['field'],row['focal_mm'],row['profile'],row['seed'],row['route'],row['status'],flush=True)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
