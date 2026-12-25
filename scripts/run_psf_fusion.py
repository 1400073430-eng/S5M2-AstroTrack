"""Local spatially varying PSF frequency fusion. Synthetic, no device I/O.
Each tile has its own simulated PSF. This is not full-frame mosaicing.
"""
import json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter
from scripts.run_apsc_psf import residuals,blur_kernel,scene,stats,N
SCHEDULES={'single300':[(300,1)],'stack15x20':[(20,15)],'stack10x30':[(30,10)],'stack5x60':[(60,5)],'mix120_6x30':[(120,1),(30,6)],'mix180_4x30':[(180,1),(30,4)],'mix240_3x20':[(240,1),(20,3)]}
def otf(k):
 h=np.zeros((N,N));h[:k.shape[0],:k.shape[1]]=k
 return np.fft.fft2(np.roll(h,(-8,-8),axis=(0,1)))
def joint_estimate(observations,kernels,weights,scale,lam=.08,adaptive=False):
 # y_i = fraction_i H_i X + n_i, variance approximated from sky + read noise.
 num=np.zeros((N,N),complex);den=np.zeros((N,N))
 for y,k,v,f in zip(observations,kernels,weights,scale):
  A=f*otf(k);num+=np.conj(A)*np.fft.fft2(y)/v
  den+=abs(A)**2/v
 freq=np.fft.fftfreq(N); fx,fy=np.meshgrid(freq,freq)
 smooth=(np.sin(np.pi*fx)**2+np.sin(np.pi*fy)**2)/2
 if adaptive:
  # Estimate radial signal power from weighted data, excluding DC; the
  # inverse-domain noise power is N^2/den. Use conservative observed SNR,
  # not a ground-truth image or a learned prior.
  raw=num/np.maximum(den,1e-12)
  noise=N*N/np.maximum(den,1e-12)
  radius=np.hypot(fx,fy)
  bands=np.floor(radius*N/2).astype(int)
  prior=np.zeros_like(den)
  for b in np.unique(bands):
   mask=(bands==b)&(radius>0)&(den>den[0,0]*.04)
   # Information-weighted unbiased estimate of preblur spectrum.
   if np.any(mask):
    w=den[mask]**2
    signal=max(0.,float(np.sum(w*(abs(raw[mask])**2-noise[mask]))/np.sum(w)))
   else:signal=0.
   prior[bands==b]=signal
  penalty=N*N/np.maximum(prior,1e-12)
  penalty[0,0]=0.
  out=np.fft.ifft2(num/(den+penalty+1e-15)).real
 else:
  out=np.fft.ifft2(num/(den+lam*den[0,0]*smooth+1e-15)).real
 return out,den
def make_scene(direction,flux):
 ref=scene(direction,flux)
 y,x=np.indices((N,N))
 # Diffuse low contrast elongated component with non-stellar texture.
 diffuse=(np.exp(-((x-32)**2/2/8**2+(y-32)**2/2/5**2))*
    (1+.14*np.cos((x-32)*.45)+.10*np.sin((y-32)*.55)))*flux*.004
 return ref+diffuse,diffuse
def assess(img,truth,diffuse):
 s=stats(img,truth);delta=img-truth
 ext=gaussian_filter(delta,3);low=gaussian_filter(truth,3)
 core=np.s_[17:48,17:48]
 s['lowfreq_nrmse']=float(np.linalg.norm(ext[core])/np.linalg.norm(low[core]))
 hi=delta-gaussian_filter(delta,2);refhi=truth-gaussian_filter(truth,2)
 s['highfreq_nrmse']=float(np.linalg.norm(hi[8:55,6:58])/np.linalg.norm(refhi[8:55,6:58]))
 return s
def main():
 ds=sorted(set(d for sch in SCHEDULES.values() for d,_ in sch))
 traj={d:residuals(d)[0] for d in ds};results=[];sample={}
 for idx in range(25):
  r=traj[300][:,idx];_,v=np.linalg.eigh(np.cov(r.T));direction=v[:,-1]
  kernels={d:blur_kernel(traj[d][:,idx]) for d in ds}
  mismatched={d:blur_kernel(traj[d][:,idx]*(.85 if d>60 else 1.0)) for d in ds}
  for flux,sky in [(1200,30),(6000,100)]:
   truth,diffuse=make_scene(direction,flux)
   for seed in range(5):
    for si,(name,sch) in enumerate(SCHEDULES.items()):
     rng=np.random.default_rng(100000*idx+100*seed+flux+si)
     obs=[];ks=[];bad=[];var=[];scales=[]
     for d,n in sch:
      f=d*n/300; avg=fftconvolve(truth,kernels[d],mode='same')*f
      obs.append(rng.poisson(np.maximum(avg+f*sky,0)).astype(float)-f*sky+rng.normal(0,3*np.sqrt(n),(N,N)))
      ks.append(kernels[d]);bad.append(mismatched[d]);var.append(f*sky+n*9);scales.append(f)
     if abs(sum(scales)-1)>1e-10:raise AssertionError('integration mismatch')
     eq,den=joint_estimate(obs,ks,var,scales)
     eqbad,_=joint_estimate(obs,bad,var,scales)
     adaptive,_=joint_estimate(obs,ks,var,scales,adaptive=True)
     adaptivebad,_=joint_estimate(obs,bad,var,scales,adaptive=True)
     for model,img in [('raw_sum',sum(obs)),('joint',eq),('mismatch',eqbad),('adaptive',adaptive),('adaptive_mismatch',adaptivebad)]:
      results.append(dict(index=idx,flux=flux,sky=sky,seed=seed,schedule=name,method=model,**assess(img,truth,diffuse)))
      if idx==24 and flux==6000 and seed==0 and model=='adaptive':sample[name]=img
     if idx==24 and flux==6000 and seed==0:sample['reference']=truth
 summary=[]
 for flux in (1200,6000):
  for name in SCHEDULES:
   for method in ['raw_sum','joint','mismatch','adaptive','adaptive_mismatch']:
    rr=[x for x in results if x['flux']==flux and x['schedule']==name and x['method']==method]
    summary.append(dict(flux=flux,schedule=name,method=method,count=len(rr),**{k:float(np.median([x[k] for x in rr])) for k in ('nrmse','lowfreq_nrmse','highfreq_nrmse','star_major_fwhm')},p90_major_fwhm=float(np.percentile([x['star_major_fwhm'] for x in rr],90)),median_abs_flux_error=float(np.median([abs(x['star_flux_error']) for x in rr]))))
 # Verify noiseless constant preserved and linear identity for DC.
 constant=np.full((N,N),5.);test,_=joint_estimate([constant*.4,constant*.6],[blur_kernel(traj[120][:,24]),blur_kernel(traj[180][:,24])],[12,18],[.4,.6])
 if np.max(abs(test-constant))>1e-8:raise AssertionError('DC')
 out=dict(scope='synthetic local tiles, perfect registration; illustrative noise; no actual camera data',schedules=SCHEDULES,regularizer=.08,dc_check=float(np.max(abs(test-constant))),summary=summary,rows=results)
 pathlib.Path('results/M2-40-fusion.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 for x in summary:
  if x['method']=='adaptive':print(x,flush=True)
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 keys=['reference','single300','stack5x60','stack10x30','mix120_6x30','mix180_4x30','mix240_3x20']
 fig,axes=plt.subplots(1,len(keys),figsize=(17,3))
 for ax,key in zip(axes,keys):
  # Equal monotone stretch, not separate auto levels.
  ax.imshow(np.arcsinh(np.maximum(sample[key],0)/8),cmap='gray',vmin=0,vmax=np.arcsinh(450/8));ax.set_title(key,fontsize=9);ax.axis('off')
 fig.suptitle('50 mm APS-C edge — 300 s equal total integration | local PSF fusion, synthetic')
 fig.tight_layout();fig.savefig('M2-40-fusion-comparison.png',dpi=180,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':main()
