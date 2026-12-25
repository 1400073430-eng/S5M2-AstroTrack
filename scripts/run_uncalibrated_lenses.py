"""Uncalibrated Panasonic L lens focal-only pinhole reference; not actual optical profile."""
import sys,pathlib,json,itertools
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from concurrent.futures import ProcessPoolExecutor
from scripts.run_panasonic_l_catalog import group
MISSING={'S PRO 24-70 F2.8':[24,35,50,70],'S PRO 70-200 F2.8':[70,100,135,200],'S PRO 70-200 F4':[70,100,135,200],'S 100-500 F5-7.1':[100,200,300,400,500],'S 18 F1.8':[18],'S 26 F8':[26],'S 20 F2.5':[20]}
if __name__=='__main__':
 args=[(dict(model=m,focal=f,abc=[0.,0.,0.],distortion='unknown'),roi) for m,fs in MISSING.items() for f in fs for roi in (1,2/3)]
 rows=[]
 with ProcessPoolExecutor(max_workers=4) as ex:
  for v in ex.map(group,args):rows.extend(v)
 for r in rows:
  if r['status']=='ideal_geometry_only':r['status']='uncalibrated_pinhole_only'
 pathlib.Path('results/M2-43-uncalibrated.json').write_text(json.dumps(dict(scope='focal-only pinhole hypothesis; explicitly not lens-specific calibration',models=MISSING,rows=rows),separators=(',',':'))+'\n')
 print('done',len(rows))
