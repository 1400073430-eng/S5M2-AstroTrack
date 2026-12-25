"""APS-C crop, local synthetic star PSF and offline restoration comparison."""
import json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.signal import fftconvolve
from astrotrack.rigid_limit import roi_grid,sensor_coordinates
from astrotrack.optimized_planner import path
from astrotrack.joint_budget import motion,support
ROI=2/3
F=50
DEC=41.26875
N=64
def residuals(duration):
 t=np.linspace(-duration/2,duration/2,1+2*int(duration/.5))
 train=roi_grid(F,ROI,9);pts=roi_grid(F,ROI,5)
 tr,a=path(train,t,DEC,F,0,duration,'midpoint_minimax')
 q=motion(pts,t,DEC,F,False)
 r=sensor_coordinates(q,tr,a)-pts
 r-=r.mean(axis=0)
 _,u=support(r)
 return r,u
def blur_kernel(r):
 k=np.zeros((17,17));q=r+8; x=np.floor(q[:,0]).astype(int);y=np.floor(q[:,1]).astype(int)
 if min(x.min(),y.min())<0 or max(x.max(),y.max())>=16:raise ValueError('kernel support')
 fx=q[:,0]-x;fy=q[:,1]-y
 for i,j,w in [(0,0,(1-fx)*(1-fy)),(1,0,fx*(1-fy)),(0,1,(1-fx)*fy),(1,1,fx*fy)]:
  np.add.at(k,(y+j,x+i),w)
 return k/k.sum()
def scene(direction,flux):
 # Isolated star + two close stars 4 px apart along local blur + faint star.
 y,x=np.indices((N,N));v=np.zeros((N,N));sigma=2.5/2.35482
 for xx,yy,f in [(16,20,flux),(42-2*direction[0],34-2*direction[1],flux*.5),(42+2*direction[0],34+2*direction[1],flux*.5),(22,46,flux*.12)]:
  u=np.exp(-((x-xx)**2+(y-yy)**2)/(2*sigma*sigma));v+=f*u/u.sum()
 return v
def wiener(data,k,alpha=.03):
 h=np.zeros_like(data);h[:k.shape[0],:k.shape[1]]=k;h=np.roll(h,(-8,-8),axis=(0,1))
 H=np.fft.fft2(h)
 return np.fft.ifft2(np.fft.fft2(data)*np.conj(H)/(abs(H)**2+alpha)).real
def stats(image,truth):
 # Fixed holdout patches for isolated star and close pair. No fitting to truth.
 star=image[12:29,8:25]; y,x=np.indices(star.shape); weights=np.maximum(star,0)
 # Positive second moments in a radius 5 aperture for comparable measurement.
 mask=(x-8)**2+(y-8)**2<=25;w=weights*mask
 sx=(x*w).sum()/max(w.sum(),1e-9);sy=(y*w).sum()/max(w.sum(),1e-9)
 cov=np.array([[((x-sx)**2*w).sum(),((x-sx)*(y-sy)*w).sum()],[((x-sx)*(y-sy)*w).sum(),((y-sy)**2*w).sum()]])/max(w.sum(),1e-9)
 eig=np.linalg.eigvalsh(cov)
 pos=(truth>0.02*truth.max()); region=np.zeros_like(pos);region[8:55,6:58]=True
 return dict(nrmse=float(np.linalg.norm((image-truth)[region])/np.linalg.norm(truth[region])),
    star_major_fwhm=float(2.35482*np.sqrt(max(eig[-1],0))),star_minor_fwhm=float(2.35482*np.sqrt(max(eig[0],0))),
    star_flux_error=float((star[mask].sum()-truth[12:29,8:25][mask].sum())/truth[12:29,8:25][mask].sum()))
def simulate():
 trajectories={d:residuals(d) for d in (20,30,60,300)}
 rows=[];example={}
 for idx in range(25):
  r=trajectories[300][0][:,idx];_,v=np.linalg.eigh(np.cov(r.T));direction=v[:,-1]
  kernels={d:blur_kernel(tr[0][:,idx]) for d,tr in trajectories.items()}
  wrong=blur_kernel(r*.85)
  for flux,sky in [(1200,30),(6000,100)]:
   truth=scene(direction,flux)
   for seed in range(5):
    rng=np.random.default_rng(seed+idx*100+int(flux))
    obs={}
    for d in (20,30,60,300):
     n=300//d;mean=fftconvolve(truth,kernels[d],mode='same')
     # Summed independent Poisson and independent read variance (3e per frame).
     obs[d]=rng.poisson(np.maximum(mean+sky,0)).astype(float)-sky+rng.normal(0,3*np.sqrt(n),(N,N))
    outputs={'single300':obs[300],'restored300_exact':wiener(obs[300],kernels[300]),'restored300_mismatch15pct':wiener(obs[300],wrong),'stack15x20':obs[20],'stack10x30':obs[30],'stack5x60':obs[60]}
    for k,img in outputs.items():rows.append(dict(index=idx,flux=flux,sky=sky,seed=seed,method=k,**stats(img,truth)))
    if idx==24 and flux==6000 and seed==0:example={'reference':truth,**outputs}
 summary=[]
 for flux in (1200,6000):
  for m in outputs:
   q=[x for x in rows if x['flux']==flux and x['method']==m]
   summary.append(dict(flux=flux,method=m,median_nrmse=float(np.median([x['nrmse'] for x in q])),p90_nrmse=float(np.percentile([x['nrmse'] for x in q],90)),median_major_fwhm=float(np.median([x['star_major_fwhm'] for x in q])),p90_major_fwhm=float(np.percentile([x['star_major_fwhm'] for x in q],90)),median_abs_flux_error=float(np.median([abs(x['star_flux_error']) for x in q]))))
 result=dict(scope='synthetic local PSF, perfect interframe registration, illustrative noise; no camera measurements',roi_fraction=ROI,raw_px=[4000,2667],trail={d:dict(max=float(max(u)),p90=float(np.percentile(u,90)),median=float(np.median(u)),per_point=u.tolist()) for d,(_,u) in trajectories.items()},summary=summary,rows=rows)
 pathlib.Path('results/M2-39-apsc-psf.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 names=['reference','single300','restored300_exact','restored300_mismatch15pct','stack15x20','stack10x30','stack5x60']
 fig,axes=plt.subplots(1,7,figsize=(17,3))
 titles=['Ideal reference','300s single','300s restored','300s PSF mismatch','15x20s stack','10x30s stack','5x60s stack']
 for ax,name,title in zip(axes,names,titles):
  ax.imshow(example[name],cmap='gray',vmin=0,vmax=500);ax.set_title(title,fontsize=9);ax.set_axis_off()
 fig.suptitle('50 mm APS-C edge: same 300 s total integration | synthetic star patches',fontsize=12)
 plt.tight_layout();fig.savefig('M2-39-apsc-comparison.png',dpi=180,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':simulate()
