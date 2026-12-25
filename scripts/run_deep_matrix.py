"""Bounded factorial depth/index experiment. No network access during solve."""
import argparse,concurrent.futures,itertools,json,os,subprocess,sys,tempfile
from pathlib import Path
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--fields-dir',required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-09.json'));a=p.parse_args()
    cases=list(itertools.product(range(3),(200,500),('bright','deep'),('legacy','expanded'),('normal','missing','distractors')))
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[];example=None
    with tempfile.TemporaryDirectory() as td:
        def run(args):
            i,c=args;field,fo,depth,mode,kind=c
            # Identical synthetic noise seed across the index/depth factors for each field/focal/kind.
            seed=100*field+10*(fo==500)+('normal','missing','distractors').index(kind)
            fallback=dict(field=field,focal_mm=fo,depth=depth,index_mode=mode,kind=kind,stars_catalog=None,detected=None,
                          status='timeout',center_error_arcsec=None,pixel_residual_p90=None,refined_matches=0)
            out=Path(td)/f'{i}.json'
            cmd=[sys.executable,'-m','astrotrack.deep_plate','--fields-dir',a.fields_dir,'--index-dir',a.index_dir,'--case',*map(str,(*c,seed)),'--output',str(out)]
            try:
                r=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15)
                if r.returncode==0:return json.loads(out.read_text())
                fallback['status']='worker_error'
            except subprocess.TimeoutExpired:pass
            return dict(row=fallback,example=None)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for c,res in zip(cases,pool.map(run,enumerate(cases))):
                row=res['row'];rows.append(row)
                if row['focal_mm']==500 and row['depth']=='deep' and row['index_mode']=='expanded' and row['status']=='correct_candidate' and example is None:
                    example=res['example']
                print(c,row['status'],flush=True)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(dict(rows=rows,example=example),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
