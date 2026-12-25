"""Compare synthesized 300s image morphology from Lensfun reference profiles."""
import json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.signal import fftconvolve
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates
from scripts.run_lensfun_reference import predict,PROFILES
from scripts.run_apsc_psf import scene,blur_kernel,stats
def main():
 rows=[];examples={}
 for profile,abc in PROFILES.items():
  p=roi_grid(50,2/3,9);v=roi_grid(50,2/3,5);t=np.linspace(-150,150,601)
  q=predict(p,[-150,0,150],abc,[41.26875,0,0,1]);fit=[minimax(p,x) for x in q]
  tr=np.stack([np.interp(t,[-150,0,150],[z[0][i] for z in fit]) for i in (0,1)],axis=-1)
  a=np.interp(t,[-150,0,150],np.unwrap([z[1] for z in fit]))
  rr=sensor_coordinates(predict(v,t,abc,[41.26875,0,0,1]),tr,a)-v
  rr-=rr.mean(axis=0)
  for idx in range(25):
   u=rr[:,idx];_,eig=np.linalg.eigh(np.cov(u.T));truth=scene(eig[:,-1],6000);k=blur_kernel(u);raw=fftconvolve(truth,k,mode='same')
   for seed in range(5):
    rng=np.random.default_rng(seed+idx*100)
    obs=rng.poisson(np.maximum(raw+100,0)).astype(float)-100+rng.normal(0,3,raw.shape)
    rows.append(dict(profile=profile,idx=idx,seed=seed,**stats(obs,truth)))
    if idx==24 and seed==0:examples[profile]=obs
  examples['reference']=scene(np.array([0.,1.]),6000)
 summary=[]
 for p in PROFILES:
  a=[r for r in rows if r['profile']==p]
  summary.append(dict(profile=p,n=len(a),median_major_fwhm=float(np.median([r['star_major_fwhm'] for r in a])),p90_major_fwhm=float(np.percentile([r['star_major_fwhm'] for r in a],90)),median_nrmse=float(np.median([r['nrmse'] for r in a]))))
 pathlib.Path('results/M2-42-lens-psf.json').write_text(json.dumps(dict(summary=summary,rows=rows),separators=(',',':'))+'\n')
 for s in summary:print(s)
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 keys=list(PROFILES);fig,ax=plt.subplots(1,len(keys),figsize=(13,3))
 for x,p in zip(ax,keys):
  x.imshow(examples[p],cmap='gray',vmin=0,vmax=500);x.set_title(p,fontsize=9);x.axis('off')
 fig.suptitle('300s APS-C corner, public lens profile models (synthetic image)')
 fig.tight_layout();fig.savefig('M2-42-lens-psf.png',dpi=170,bbox_inches='tight')
if __name__=='__main__':main()
