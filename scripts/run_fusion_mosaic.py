"""Overlapping tile fusion on a 320x320 synthetic image at APS-C-normalized field coordinates."""
import pathlib,sys,json
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter
from scripts.run_apsc_psf import residuals,blur_kernel
from scripts.run_psf_fusion import joint_estimate
N=320;T=64;STEP=32
def weights(x,y):
 gx=np.clip(x,0,1)*4;gy=np.clip(y,0,1)*4; ix=np.minimum(np.floor(gx).astype(int),3);iy=np.minimum(np.floor(gy).astype(int),3)
 fx=gx-ix;fy=gy-iy
 return [(iy*5+ix,(1-fx)*(1-fy)),(iy*5+ix+1,fx*(1-fy)),((iy+1)*5+ix, (1-fx)*fy),((iy+1)*5+ix+1,fx*fy)]
def kernel_at(k,x,y):
 return sum(k[int(i)]*w for i,w in weights(x,y))
def forward(truth,k):
 y,x=np.indices(truth.shape);idx=weights(x/(N-1),y/(N-1));out=np.zeros_like(truth)
 # Detector-coordinate PSF interpolation at each pixel; independent of tiles.
 for j,kernel in enumerate(k):
  w=sum(np.where(i==j,v,0.) for i,v in idx)
  out+=w*fftconvolve(truth,kernel,mode='same')
 return out
def reconstruct(obs,ks,variance,scales,local=True):
 out=np.zeros((N,N));norm=np.zeros_like(out)
 u=np.hanning(T+2)[1:-1];win=np.outer(u,u)
 for y in range(0,N-T+1,STEP):
  for x in range(0,N-T+1,STEP):
   k=[kernel_at(a,(x+(T-1)/2)/(N-1),(y+(T-1)/2)/(N-1)) if local else a[12] for a in ks]
   q,_=joint_estimate([o[y:y+T,x:x+T] for o in obs],k,variance,scales,adaptive=True)
   out[y:y+T,x:x+T]+=q*win;norm[y:y+T,x:x+T]+=win
 if norm.min()<=0:raise AssertionError('coverage')
 return out/norm,norm
def scene(seed):
 rng=np.random.default_rng(seed);y,x=np.indices((N,N))
 stars=np.zeros((N,N))
 for _ in range(120):
  xx,yy=rng.integers(12,N-12,2);stars[yy,xx]+=rng.uniform(400,4000)
 p=gaussian_filter(stars,2.5/2.35482)
 X=(x-N/2)*.9+(y-N/2)*.42;Y=-(x-N/2)*.42+(y-N/2)*.9
 ext=16*np.exp(-(X**2/(2*42**2)+Y**2/(2*13**2)))*(1+.2*np.cos(X*.17)*np.cos(Y*.21))
 return p+ext
def metric(img,truth):
 sl=np.s_[16:-16,16:-16]; e=img-truth
 # Seam bands are same truth-reference error metric, not an image discontinuity proof.
 y,x=np.indices(e.shape); mask=((x%STEP<=1)|(x%STEP>=STEP-1)|(y%STEP<=1)|(y%STEP>=STEP-1));mask[:16]=False;mask[-16:]=False;mask[:,:16]=False;mask[:,-16:]=False
 inner=np.zeros_like(mask);inner[sl]=True;other=inner&~mask
 return dict(nrmse=float(np.linalg.norm(e[sl])/np.linalg.norm(truth[sl])),lowfreq_nrmse=float(np.linalg.norm(gaussian_filter(e,3)[sl])/np.linalg.norm(gaussian_filter(truth,3)[sl])),seam_rmse_ratio=float(np.sqrt(np.mean(e[mask]**2))/np.sqrt(np.mean(e[other]**2))))
def main():
 ks={d:[blur_kernel(residuals(d)[0][:,idx]) for idx in range(25)] for d in (30,60,180,300)}
 rows=[];example={}
 for seed in range(3):
  truth=scene(seed)
  for name,sch in [('single300',[(300,1)]),('stack5x60',[(60,5)]),('mix180_4x30',[(180,1),(30,4)])]:
   rng=np.random.default_rng(seed+100);obs=[];k=[];var=[];sc=[]
   for d,n in sch:
    f=d*n/300; sky=60
    obs.append(rng.poisson(np.maximum(f*(forward(truth,ks[d])+sky),0)).astype(float)-f*sky+rng.normal(0,3*np.sqrt(n),truth.shape));k.append(ks[d]);var.append(f*sky+9*n);sc.append(f)
   loc,norm=reconstruct(obs,k,var,sc,True);glob,_=reconstruct(obs,k,var,sc,False)
   for m,img in [('raw',sum(obs)),('local_psf',loc),('center_psf_only',glob)]:rows.append(dict(seed=seed,schedule=name,method=m,coverage=float(np.mean(norm>0)),**metric(img,truth)))
   if seed==0:example[name]=loc;example['reference']=truth
 print(json.dumps(rows,indent=2))
 pathlib.Path('results/M2-40-mosaic.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(1,4,figsize=(12,3))
 for ax,key in zip(axes,['reference','single300','stack5x60','mix180_4x30']):
  ax.imshow(np.arcsinh(np.maximum(example[key],0)/5),cmap='gray',vmin=0,vmax=np.arcsinh(250/5));ax.set_title(key);ax.axis('off')
 fig.suptitle('Synthetic field: spatial PSF and 50% overlap, equal 300 s integration')
 fig.tight_layout();fig.savefig('M2-40-fusion-mosaic.png',dpi=170,bbox_inches='tight')
if __name__=='__main__':main()
