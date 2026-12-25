"""Bound every synthetic plate solve in a separate local worker."""
import argparse,concurrent.futures,itertools,json,os,subprocess,sys,tempfile
from pathlib import Path

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--catalog',required=True)
    p.add_argument('--index-dir',required=True)
    p.add_argument('--output',type=Path,default=Path('results/M2-08-bounded.json'))
    a=p.parse_args()
    cases=list(enumerate(itertools.product((24,35,50,100,200,500),((83,-5),(150,20),(280,40)),('normal','missing','distractors'))))
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    with tempfile.TemporaryDirectory() as td:
        def run(c):
            i,(f,(ra,dec),kind)=c
            row=dict(focal_mm=f,truth_ra_deg=ra,truth_dec_deg=dec,kind=kind,stars_catalog=None,detected=None,elapsed_s=15.,status='timeout',center_error_arcsec=None,pixel_residual_p90=None,logodds=None)
            path=Path(td)/f'{i}.json'
            cmd=[sys.executable,'-m','astrotrack.blind_solve','--catalog',a.catalog,'--index-dir',a.index_dir,'--single',str(i),str(f),str(ra),str(dec),kind,'--output',str(path)]
            try:
                r=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15)
                if r.returncode==0:return json.loads(path.read_text())
                row['status']='worker_error'
            except subprocess.TimeoutExpired:pass
            return {'rows':[row]}
        rows=[];example=None
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for c,result in zip(cases,pool.map(run,cases)):
                rows+=result['rows']
                if example is None and result.get('example'):example=result['example']
                print(c[0],rows[-1]['status'],flush=True)
        for f in (24,100):
            from astrotrack.blind_solve import detect,render
            import numpy as np
            count=len(detect(render(np.empty((0,2)),np.empty(0),f,'blank')))
            rows.append(dict(focal_mm=f,truth_ra_deg=None,truth_dec_deg=None,kind='blank',stars_catalog=0,detected=count,elapsed_s=0.,status='insufficient_stars' if count<10 else 'unexpected',center_error_arcsec=None,pixel_residual_p90=None,logodds=None))
        a.output.parent.mkdir(parents=True,exist_ok=True)
        a.output.write_text(json.dumps(dict(rows=rows,example=example),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
