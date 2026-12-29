"""Synthetic full-sensor pixel frames, detection and matching without truth IDs.
No images from a physical camera, no device commands.
"""
import itertools,json,math,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.ndimage import label,find_objects
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
from scripts.run_lensfun_reference import predict
from scripts.run_panasonic_l_catalog import PROFILES
from scripts.run_sensor_preshot_fusion import orient_stage,angle_params,local_axis,angular
from astrotrack.rigid_limit import roi_grid
W,H=6000,4000
C=np.array([(W-1)/2,(H-1)/2])
TIMES=np.array([0.,20.,40.,60.,90.])
def render(p,flux,seed,weak,fault=False):
 rng=np.random.default_rng(seed)
 # explicit synthetic background + read noise; star signal Poisson sampled.
 sig=6. if weak else 3.
 im=np.ascontiguousarray(rng.standard_normal((H,W),dtype=np.float32)*sig+100)
 for j,(x,y) in enumerate(p+C):
  if fault and rng.random()<.12: continue
  x0,y0=int(x)-6,int(y)-6
  if x0<0 or y0<0 or x0+13>W or y0+13>H:continue
  Y,X=np.mgrid[y0:y0+13,x0:x0+13];u=np.exp(-((X-x)**2+(Y-y)**2)/(2*1.1**2));u*=flux[j]/u.sum()
  im[y0:y0+13,x0:x0+13]+=rng.poisson(u).astype(np.float32)
 if fault:
  # bright sensor defects and false point-like detections, location changes
  # across frames. They do not provide correspondence labels to detector.
  for _ in range(45):
   x,y=rng.integers(6,W-6),rng.integers(6,H-6)
   im[y,x]+=rng.uniform(100,800)
 return im
def detect(im,binning):
 # Robust background estimate on decimated samples; threshold components.
 med=float(np.median(im[::16,::16]));sigma=max(1.,float(1.4826*np.median(abs(im[::16,::16]-med))))
 lab,n=label(im>med+5*sigma);out=[]
 for i,sl in enumerate(find_objects(lab),1):
  if sl is None:continue
  m=lab[sl]==i
  if m.sum()<(3 if binning==1 else 1) or m.sum()>130:continue
  yy,xx=np.indices(m.shape);w=np.maximum(im[sl]-med,0)*m
  flux=w.sum()
  if flux<=0:continue
  x=(xx*w).sum()/flux+sl[1].start;y=(yy*w).sum()/flux+sl[0].start
  # In raw frame use a fixed 7x7 photometric aperture, not thresholded core.
  if binning==1:
   ix,iy=int(round(x)),int(round(y))
   if min(ix,iy)<4 or ix>=im.shape[1]-4 or iy>=im.shape[0]-4:continue
   yy,xx=np.mgrid[iy-3:iy+4,ix-3:ix+4];w=np.maximum(im[iy-3:iy+4,ix-3:ix+4]-med,0)
   x=float((xx*w).sum()/w.sum());y=float((yy*w).sum()/w.sum())
  out.append([x,y,float(flux)])
 out=np.array(sorted(out,key=lambda q:-q[2])[:250],float).reshape(-1,3)
 # Pixel centers under digital box aggregation: x_raw=bin*(x+0.5)-0.5.
 out[:,:2]=binning*(out[:,:2]+.5)-.5-C
 return out
def project(points,t,lens,params):
 # Convert the input and output grid, keeping both focal length and distortion
 # normalization in physical units. Existing profiles use the nominal grid.
 ratio=lens.get('pixel_ratio',1.)
 return predict(points*ratio,t,lens['abc'],params)/ratio

def match(ref,det,l,prior,t,binning):
 if len(ref)==0 or len(det)==0:return {}
 guess=project(ref[:,:2],[t],l,prior)[0]
 kd=cKDTree(det[:,:2]);dist,j=kd.query(guess)
 reverse=cKDTree(guess).query(det[:,:2])[1]
 # Radius scales with preview pixel sampling but capped in raw coords.
 radius=max(10.,2.5*binning)
 pairs={}
 for i,d in enumerate(dist):
  jj=int(j[i]);ratio=det[jj,2]/max(ref[i,2],1.)
  if d<radius and reverse[jj]==i and .2<ratio<5.:pairs[i]=jj
 return pairs
def fit_feedback(dets,truth_positions,l,prior,binning):
 ref=dets[0]
 maps=[match(ref,x,l,prior,t,binning) for x,t in zip(dets[1:],TIMES[1:])]
 ids=sorted(set.intersection(*(set(m) for m in maps))) if maps else []
 # Independent truth labels only for evaluation; not used by match/fit.
 good=0
 if len(ids):
  trueid=cKDTree(truth_positions[0]).query(ref[ids,:2])[1]
  for k,i in enumerate(ids):
   good+=int(all(cKDTree(truth_positions[j+1]).query(dets[j+1][maps[j][i],:2])[1]==trueid[k] for j in range(len(maps))))
 result=dict(matched=len(ids),correct_matches=good,detected=[len(d) for d in dets])
 if len(ids)<30:return dict(result,status='blocked',reason='insufficient_tracks')
 x=ref[ids,:2];obs=np.array([dets[j+1][[maps[j][i] for i in ids],:2] for j in range(4)])
 if np.ptp(x[:,0])<3400 or np.ptp(x[:,1])<2200:return dict(result,status='blocked',reason='coverage')
 # Every fifth track heldout; last (90s) frame held out from fitting.
 order=np.argsort(x[:,0]);valid=order[::5];train=np.setdiff1d(np.arange(len(x)),valid)
 noise=max(.06,.10*binning)
 def fun(a):return (predict(x[train],TIMES[1:4],l['abc'],a)-obs[:3,train]).ravel()
 lo=np.array(prior)+[-2,-5,-.08,-.8];hi=np.array(prior)+[2,5,.08,.8]
 fit=least_squares(fun,prior,bounds=(lo,hi),loss='soft_l1',f_scale=2.5*noise,x_scale=[1,1,.02,.2],max_nfev=100)
 v0=float(np.median(np.linalg.norm(predict(x[valid],[60,90],l['abc'],prior)-obs[2:,valid],axis=-1)))
 v1=float(np.median(np.linalg.norm(predict(x[valid],[60,90],l['abc'],fit.x)-obs[2:,valid],axis=-1)))
 # Frame-resolution and absolute WCS prior consistency remain independent gates.
 axis_consistent=angular(local_axis(fit.x[0],fit.x[1]),local_axis(prior[0],prior[1]))<=.09
 adopt=bool(fit.success and v0-v1>max(.03,noise*.35) and v1<.9*v0 and axis_consistent)
 return dict(result,status='feedback' if adopt else 'prior_only',selected=np.asarray(fit.x if adopt else prior).tolist(),prior=prior,held_prior=v0,held_feedback=v1,axis_consistent=axis_consistent)
def run(l,seed,weak,fault):
 rng=np.random.default_rng(seed+1000);truth=np.array([41.26875,0.,math.log(l['focal']/50)+.002,1.08])
 # Randomly located stars, not a real catalogue; ensure no close blends.
 stars=[]
 for _ in range(4000):
  q=rng.uniform([-2750,-1750],[2750,1750])
  if not stars or min(np.linalg.norm(np.asarray(stars)-q,axis=1))>100:stars.append(q)
  if len(stars)==150:break
 p=np.array(stars);flux=np.exp(rng.uniform(np.log(150 if weak else 600),np.log(1800 if weak else 8000),len(p)))
 truth_positions=predict(p,TIMES,l['abc'],truth)
 ori,_=orient_stage(l,seed,'normal',41.26875,0)
 if ori['status']!='conditional':raise AssertionError('synthetic orientation')
 prior=[*angle_params(ori['axis']),math.log(l['focal']/50),1.]
 all_d={b:[] for b in (1,5,10)};sample=None
 for i,pos in enumerate(truth_positions):
  raw=render(pos,flux,seed*100+i,weak,fault)
  all_d[1].append(detect(raw,1))
  for b in (5,10):
   preview=raw.reshape(H//b,b,W//b,b).sum(axis=(1,3),dtype=np.float32)
   all_d[b].append(detect(preview,b))
   if b==5 and i==0 and seed==0 and not weak and not fault and l['focal']==50:sample=preview.copy()
  del raw
 chk=roi_grid(l['focal'],1,19);actual=predict(chk,[300],l['abc'],truth)
 def err(a):return float(np.percentile(np.linalg.norm(predict(chk,[300],l['abc'],a)-actual,axis=-1),95))
 rows=[]
 for b,d in all_d.items():
  result=fit_feedback(d,truth_positions,l,prior,b)
  rows.append(dict(model=l['model'],focal=l['focal'],seed=seed,weak=weak,fault=fault,binning=b,prior_error=err(prior),**result))
  if 'selected'in result:rows[-1]['selected_error']=err(result['selected'])
 if sample is not None:
  import matplotlib;matplotlib.use('Agg')
  import matplotlib.pyplot as plt
  fig,ax=plt.subplots(figsize=(9,6));ax.imshow(sample,cmap='gray',vmin=2500,vmax=3000)
  pts=(all_d[5][0][:,:2]+C+.5)/5-.5
  ax.scatter(pts[:,0],pts[:,1],s=12,facecolors='none',edgecolors='lime',linewidths=.5);ax.set_title('Simulated pre-shot 1200x800: detected stars, no input labels');ax.axis('off')
  fig.savefig('M2-46-preview-detection.png',dpi=150,bbox_inches='tight');plt.close(fig)
 return rows
def main():
 ls=[next(x for x in PROFILES if x['model']==m and x['focal']==f) for m,f in [('Lumix S 50/F1.4',50),('LUMIX S 28-200/F4-7.1',200)]]
 rows=[]
 for args in itertools.product(ls,range(2),(False,True),(False,True)):
  rr=run(*args);rows.extend(rr);print('done',args[0]['focal'],args[1:],[(q['binning'],q['status'],q['matched'],q.get('selected_error')) for q in rr],flush=True)
 summary=[]
 for b,weak,fault in itertools.product((1,5,10),(False,True),(False,True)):
  v=[r for r in rows if (r['binning'],r['weak'],r['fault'])==(b,weak,fault)]
  a=[r for r in v if 'selected_error'in r]
  summary.append(dict(binning=b,weak=weak,fault=fault,count=len(v),accepted=len(a),feedback=sum(x['status']=='feedback' for x in a),matches_median=float(np.median([x['matched'] for x in v])),match_correct=sum(x['correct_matches'] for x in v),matches_total=sum(x['matched'] for x in v),selected_p95_median=float(np.median([x['selected_error'] for x in a])) if a else None,prior_p95_median=float(np.median([x['prior_error'] for x in v])),worse=sum(x['selected_error']>x['prior_error']+1e-6 for x in a)))
 out=dict(scope='synthetic random star field, native pixel simulation plus box-sum preview; no real S52 image or catalog',rows=rows,summary=summary)
 pathlib.Path('results/M2-46-pixel-feedback.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 for x in summary:print(x)
if __name__=='__main__':main()
