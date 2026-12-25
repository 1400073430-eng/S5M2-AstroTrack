"""Report actual sampled within-exposure trails separately from strict pass."""
import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.optimized_planner import evaluate
from scripts.run_pentax_tight import TIGHT
from concurrent.futures import ProcessPoolExecutor
def run(roi):
 v=[evaluate(41.26875,50,300,roi,sign=s,geometry_signs=g,error_profile=TIGHT,dt=.25,ntrain=9,ncheck=18) for s,g in itertools.product((-1,1),itertools.product((-1,1),repeat=3))]
 return dict(roi=roi,**{k:max(x[k] for x in v) for k in ('model_px','joint_px','direct_median_px','direct_p90_px','direct_px','summed_median_px','summed_p90_px','corner_px')})
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as p: out=list(p.map(run,[.25,.30,.35,.40,.50,1]))
 for r in out: print(r,flush=True)
 pathlib.Path('results/M2-38-crop.json').write_text(json.dumps(out,indent=2)+'\n')
