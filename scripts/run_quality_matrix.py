"""Bounded quality benchmark; preserve failed and timed-out rows."""
import argparse,concurrent.futures,itertools,json,os,subprocess,sys,tempfile
from pathlib import Path
from astrotrack.plate_quality import PROFILES

def main():
    p=argparse.ArgumentParser();p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-10.json'));a=p.parse_args()
    cases=list(itertools.product(range(3),(200,500),PROFILES,range(2)))
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def run(args):
            i,(f,fo,q,r)=args;seed=100*f+10*(fo==500)+r
            out=Path(td)/f'{i}.json'
            fallback=dict(field=f,focal_mm=fo,profile=q,seed=seed,stars_catalog=None,detected=None,matched_detections=None,centroid_p90_px=None,status='timeout',center_error_arcsec=None,pixel_residual_p90=None,refined_matches=0)
            cmd=[sys.executable,'-m','astrotrack.plate_quality','--fields-dir',a.fields_dir,'--index-dir',a.index_dir,'--case',str(f),str(fo),q,str(seed),'--output',str(out)]
            try:
                proc=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15)
                if proc.returncode==0:return json.loads(out.read_text())
                fallback['status']='worker_error';fallback['error']=proc.stderr.decode(errors='replace')[-1000:]
            except subprocess.TimeoutExpired:pass
            return fallback
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(run,enumerate(cases)):
                rows.append(row);print(row['field'],row['focal_mm'],row['profile'],row['seed'],row['status'],flush=True)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(dict(profiles=PROFILES,rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
