"""Offline optical composition orientation study, no camera control."""
import itertools,json,math,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from astrotrack.joint_budget import support
from scripts.run_panasonic_l_catalog import PROFILES
from scripts.run_lensfun_reference import forward,inverse
from scripts.run_star_feedback import field
def eval_roll(args):
 l,roi,roll=args; f=l['focal'];abc=l['abc'];p=roi_grid(f,roi,9);v=roi_grid(f,roi,18);t=np.linspace(-150,150,301)
 def project(p,t):return forward(field(inverse(p,abc),t,[41.26875,roll,math.log(f/50),0]),abc)
 q=project(p,[-150,0,150]);fits=[minimax(p,x) for x in q]
 tr=np.stack([np.interp(t,[-150,0,150],[z[0][i] for z in fits]) for i in (0,1)],axis=-1);a=np.interp(t,[-150,0,150],np.unwrap([z[1] for z in fits]))
 true=project(v,t);_,u=support(sensor_coordinates(true,tr,a)-v)
 lo=pair_trail_lower(true[0],true[-1])
 if max(u)<lo-1e-5:raise AssertionError('pair lower')
 return dict(model=l['model'],focal=f,roi=roi,roll_deg=roll,max_px=float(max(u)),p90_px=float(np.percentile(u,90)),pair_lower_px=lo)
if __name__=='__main__':
 ls=[next(x for x in PROFILES if x['model']==m and x['focal']==f) for m,f in [('Lumix S 35/F1.8',35),('Lumix S 50/F1.4',50),('LUMIX S 50/F1.8',50),('Lumix S 70-300/F4.5-5.6',70)]]
 args=list(itertools.product(ls,(1,2/3),range(0,180,15)))
 with ProcessPoolExecutor(max_workers=4) as ex:rows=list(ex.map(eval_roll,args))
 for l in ls:
  for roi in (1,2/3):
   r=[x for x in rows if x['model']==l['model'] and x['roi']==roi]
   print(l['model'],roi,'0°',r[0]['max_px'],'best',min(r,key=lambda x:x['max_px']))
 pathlib.Path('results/M2-44-orientation.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
