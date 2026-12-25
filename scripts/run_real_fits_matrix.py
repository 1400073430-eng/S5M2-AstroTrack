"""Bounded real FITS detector/preprocessing comparison."""
import argparse,concurrent.futures,itertools,json,os,subprocess,sys,tempfile
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('--images-dir',type=Path,required=True);p.add_argument('--index-dir',required=True)
    p.add_argument('--origin',choices=['fits','zero'],default='fits');p.add_argument('--output',type=Path,default=Path('results/M2-14.json'));a=p.parse_args()
    cases=list(itertools.product(sorted(a.images_dir.glob('dss-*.fits')),('raw-baseline','raw-multi','prep-baseline','prep-multi')))
    if not cases:raise ValueError('no FITS files')
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(x for x in sys.path if x),OPENBLAS_NUM_THREADS='1')
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        def run(args):
            i,(image,method)=args;out=Path(td)/f'{i}.json'
            fallback=dict(file=image.name,method=method,status='timeout')
            cmd=[sys.executable,'-m','astrotrack.real_fits','--image',str(image),'--method',method,'--scale','12','--origin',a.origin,'--index-dir',a.index_dir,'--output',str(out)]
            try:
                proc=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=25)
                if proc.returncode==0:return json.loads(out.read_text())
                fallback['status']='worker_error';fallback['error']=proc.stderr.decode(errors='replace')[-600:]
            except subprocess.TimeoutExpired:pass
            if out.exists():
                row=json.loads(out.read_text());row['status']=fallback['status'];return row
            return fallback
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(run,enumerate(cases)):
                rows.append(row);print(row['file'],row['method'],row['status'],row.get('reference_metrics'),flush=True)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
