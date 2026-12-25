"""Lensfun public measured profile reference, not measurement of user's lens.
Independently implements documented Hugin/PTLens radius mapping.
"""
import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.optimize import least_squares
from astrotrack.model import PIXEL_UM
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from astrotrack.joint_budget import support
from scripts.run_star_feedback import field

# Numerical profile entries from Lensfun contributors, mil-panasonic.xml,
# blob 1965d4c35172351f1b39279322d3b2b7b194c1e6; CC BY-SA 3.0.
# Source: https://github.com/lensfun/lensfun/blob/master/data/db/mil-panasonic.xml
# The independent implementation is separate from the third-party data.
PROFILES={
 'pinhole':(0.,0.,0.),
 'S50_F1.8':(-.00801197,.0117108,1.28338e-6),
 'S50_F1.4':(-.00253775,-.0134736,-.0101108),
 'S20-60_at50':(-.00208,.01335,-.0009),
 'S24-105_at50':(.0040132,-.0094748,.0076177)
}
# Hugin PTLens coefficients normalized to half 24mm image height for crop=1,
# 3:2 profile. S5M2 pixel pitch uses nominal 35.6 mm / 6000.
R=12000/PIXEL_UM
def forward(p,abc,scale=1.):
 a,b,c=np.asarray(abc)*scale;d=1-a-b-c
 r=np.linalg.norm(p,axis=-1)/R
 return p*(a*r**3+b*r**2+c*r+d)[...,None]
def inverse(p,abc,scale=1.):
 a,b,c=np.asarray(abc)*scale;d=1-a-b-c
 rd=np.linalg.norm(p,axis=-1)/R;ru=rd.copy()
 for _ in range(12):
  der=4*a*ru**3+3*b*ru**2+2*c*ru+d
  if np.any(der<.5):raise ValueError('nonmonotone sample')
  ru-=(ru*(a*ru**3+b*ru**2+c*ru+d)-rd)/der
 return p*np.divide(ru,rd,out=np.ones_like(ru),where=rd>0)[...,None]
def predict(p,t,abc,params):
 # nominal 50mm optical map; if real focal absent PTLens near-axis effective
 # focal = nominal*d, as in Lensfun. Distortion applied only once.
 d,roll,logf,scale=params
 q=inverse(np.asarray(p),abc,scale)
 return forward(field(q,t,[d,roll,logf,0]),abc,scale)
def eval_ideal(profile,roi,duration):
 abc=PROFILES[profile];params=[41.26875,0,0,1]
 train=roi_grid(50,roi,9);test=roi_grid(50,roi,18);t=np.linspace(-duration/2,duration/2,2*int(np.ceil(duration))+1)
 if np.max(abs(forward(inverse(test,abc),abc)-test))>1e-7:raise AssertionError('roundtrip')
 q=predict(train,t[[0,len(t)//2,-1]],abc,params);fits=[minimax(train,z) for z in q]
 tr=np.stack([np.interp(t,t[[0,len(t)//2,-1]],[z[0][i] for z in fits]) for i in (0,1)],axis=-1)
 a=np.interp(t,t[[0,len(t)//2,-1]],np.unwrap([z[1] for z in fits]))
 actual=predict(test,t,abc,params);_,u=support(sensor_coordinates(actual,tr,a)-test)
 lo=pair_trail_lower(actual[0],actual[-1])
 if max(u)<lo-1e-6:raise AssertionError('lower bound')
 return dict(profile=profile,roi=roi,seconds=duration,pair_lower=float(lo),max_px=float(max(u)),p90=float(np.percentile(u,90)),real_focal_reference=50*(1-sum(abc)),radial_mm=float(max(np.linalg.norm(tr,axis=1))*PIXEL_UM/1000))
def feedback(profile,seed,noise):
 rng=np.random.default_rng(seed)
 abc=PROFILES[profile];true=np.array([41.26875,.15,.003,1+rng.uniform(-.15,.15)])
 prior=np.array([true[0]+.2,true[1]+.2,0,1])
 p=np.column_stack((rng.uniform(-2850,2850,120),rng.uniform(-1900,1900,120)))
 t=np.array([20.,40.,60.]);q0=p+rng.normal(0,noise,p.shape);obs=predict(p,t,abc,true)+rng.normal(0,noise,(3,len(p),2))
 held=predict(p[90:],[90],abc,true)+rng.normal(0,noise,(1,30,2))
 # robust fit on 90 stars. The profile family/coefficients are known in
 # this synthetic test; perturb strength, pose and focal length.
 def solve(name,profile):
  a=PROFILES[profile]
  def fun(x):return (predict(q0[:90],t,a,x)-obs[:,:90]).ravel()
  x=least_squares(fun,prior,bounds=([-89,-10,-.1,.1],[89,10,.1,2.]),loss='soft_l1',f_scale=max(.1,2.5*noise),x_scale=[1,1,.01,.1],max_nfev=100).x
  # separate validation set at 90s plus truly independent 300s simulated truth.
  val=float(np.median(np.linalg.norm(predict(q0[90:],[90],a,x)-held,axis=-1)))
  test=roi_grid(50,1,19);actual=predict(test,[300],abc,true)
  err=float(np.percentile(np.linalg.norm(predict(test,[300],a,x)-actual,axis=-1),95))
  return dict(method=name,model_profile=profile,validation_median_px=val,p95_300s_px=err,fit=x.tolist())
 out=[solve('correct_profile' if q==profile else 'pinhole_feedback' if q=='pinhole' else 'wrong_profile',q) for q in PROFILES]
 ranked=sorted(out,key=lambda x:x['validation_median_px'])
 selected=ranked[0]['model_profile'] if ranked[1]['validation_median_px']-ranked[0]['validation_median_px']>max(noise*.25,.02) else None
 test=roi_grid(50,1,19)
 priorerr=float(np.percentile(np.linalg.norm(predict(test,[300],abc,prior)-predict(test,[300],abc,true),axis=-1),95))
 return dict(profile=profile,seed=seed,noise=noise,prior_p95=priorerr,selected_profile=selected,results=out)

def main():
 rows=[eval_ideal(p,r,s) for p,r,s in itertools.product(PROFILES,(1,2/3,.5,.25),(30,60,120,300))]
 fb=[feedback(p,k,n) for p,k,n in itertools.product(list(PROFILES)[1:],range(8),(.05,.2))]
 for x in rows:
  if x['seconds']==300 and x['roi'] in (1,2/3):print(x)
 for p in list(PROFILES)[1:]:
  for n in (.05,.2):
   a=[r for r in fb if r['profile']==p and r['noise']==n]
   print('feedback',p,n,np.median([r['prior_p95'] for r in a]),[(m,np.median([x['p95_300s_px'] for r in a for x in r['results'] if x['method']==m])) for m in ['correct_profile','pinhole_feedback','wrong_profile']])
 pathlib.Path('results/M2-42-lens-reference.json').write_text(json.dumps(dict(scope='public Lensfun measurements as synthetic priors, not the user camera or lens; scalar distortion approximation',profiles=PROFILES,profile_blob_sha='1965d4c35172351f1b39279322d3b2b7b194c1e6',rows=rows,feedback=fb),separators=(',',':'))+'\n')
if __name__=='__main__':main()
