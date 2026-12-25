"""Synthetic pre-shot star-field motion calibration. Read-only/offline mathematical model."""
import pathlib,sys,json,itertools
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.optimize import least_squares
from astrotrack.model import basis,geometry,OMEGA
from astrotrack.joint_budget import rotate,support,motion
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower

def field(p,t,params,k2=0.):
 # params dec_deg, roll_deg, log focal ratio to 50mm, Brown radial k1.
 d,roll,logf,k=params
 _,_,f=geometry(50*np.exp(logf))
 a=np.radians(roll)
 q=rotate(np.asarray(p),-a)/f
 r=np.linalg.norm(q,axis=1);z=r.copy()
 for _ in range(8):z-=(z*(1+k*z*z+k2*z**4)-r)/(1+3*k*z*z+5*k2*z**4)
 local=np.column_stack((q*np.divide(z,r,out=np.ones_like(r),where=r>0)[:,None],np.ones(len(p))))
 b=basis(d);rays=local@b.T
 beta=-OMEGA*np.asarray(t)[:,None];c,s=np.cos(beta),np.sin(beta)
 x,y,z=rays.T
 v=np.stack((c*x-s*y,s*x+c*y,np.broadcast_to(z,(len(t),len(p)))),axis=-1)@b
 if np.any(v[...,2]<=0):raise ValueError('invalid projected ray')
 uv=v[...,:2]/v[...,2,None]
 r2=np.sum(uv*uv,axis=-1)[...,None]
 uv*=1+k*r2+k2*r2*r2
 return rotate(f*uv,a)

def estimate(p,obs,t,prior,noise):
 if len(p)<20:return None,{'gate':'insufficient_stars'}
 if np.ptp(p[:,0])<3500 or np.ptp(p[:,1])<2300:return None,{'gate':'insufficient_field_coverage'}
 lo=[-89,-10,-.15,-.3];hi=[89,10,.15,.3]
 def fun(x,mask): return (field(p[mask],t,x)-obs[:,mask]).ravel()
 mask=np.ones(len(p),bool);sc=max(noise,.03)
 fit=least_squares(fun,prior,args=(mask,),bounds=(lo,hi),loss='soft_l1',f_scale=2.5*sc,x_scale=[1,1,.02,.05],max_nfev=100)
 err=np.linalg.norm(field(p,t,fit.x)-obs,axis=-1)
 mask=np.max(err,axis=0)<max(.25,6*sc)
 if mask.sum()<20 or mask.mean()<.65:return None,{'gate':'inlier_failure','inliers':int(mask.sum())}
 if np.ptp(p[mask,0])<3500 or np.ptp(p[mask,1])<2300:return None,{'gate':'inlier_coverage'}
 fit=least_squares(fun,fit.x,args=(mask,),bounds=(lo,hi),loss='soft_l1',f_scale=2.5*sc,x_scale=[1,1,.02,.05],max_nfev=100)
 # Scaled local observability, not a rigorous statistical certificate.
 sv=np.linalg.svd(fit.jac*np.array([1,1,.02,.05]),compute_uv=False)
 cond=float(sv[0]/max(sv[-1],1e-12))
 p90=float(np.percentile(np.linalg.norm(field(p[mask],t,fit.x)-obs[:,mask],axis=-1),90))
 if not fit.success or cond>5000 or p90>max(.25,4*sc):return None,{'gate':'fit_quality','condition':cond,'p90':p90}
 return fit.x,dict(gate='conditional_fit',inliers=int(mask.sum()),condition=cond,inlier_p90=p90)

def predict_error(params,true,points):
 return float(np.percentile(np.linalg.norm(field(points,[300],params)-field(points,[300],true),axis=-1),95))

def trail_compare(true,pred,roi):
 train=roi_grid(50,roi,9);test=roi_grid(50,roi,18);t=np.linspace(-150,150,601)
 q=field(train,[-150,0,150],pred);fit=[minimax(train,z) for z in q]
 tr=np.stack([np.interp(t,[-150,0,150],[z[0][i] for z in fit]) for i in (0,1)],axis=-1)
 a=np.interp(t,[-150,0,150],np.unwrap([z[1] for z in fit]))
 truth=field(test,t,true);coords=sensor_coordinates(truth,tr,a);_,u=support(coords-test)
 return dict(max_px=float(max(u)),p90_px=float(np.percentile(u,90)),pair_lower_px=pair_trail_lower(truth[0],truth[-1]))

def case(seed,baseline,noise,k,wrong):
 rng=np.random.default_rng(seed+int(1000*noise)+int(100*baseline)+int(1000*(k+.1)))
 true=np.array([41.26875+rng.uniform(-.1,.1),rng.uniform(-.3,.3),rng.uniform(-.005,.005),k])
 prior=true+np.array([.2,.2,.002,-k])
 p=np.column_stack((rng.uniform(-2850,2850,100),rng.uniform(-1900,1900,100)))
 chk=roi_grid(50,1,19)
 t=np.array([baseline/3,2*baseline/3,baseline])
 p0=p+rng.normal(0,noise,p.shape)
 obs=field(p,t,true)+rng.normal(0,noise,(3,len(p),2))
 if wrong:
  ids=rng.choice(len(p),10,replace=False)
  obs[-1,ids]+=rng.uniform(-20,20,(10,2))
 fit,diag=estimate(p0[:80],obs[:,:80],t,prior,noise)
 row=dict(seed=seed,baseline=baseline,noise=noise,k=k,outliers=wrong,prior_error=predict_error(prior,true,chk),**diag)
 if fit is not None:
  # Independent withheld stars and one later short observation (not fitted).
  vt=np.array([baseline,1.5*baseline])
  vobs=field(p[80:],vt,true)+rng.normal(0,noise,(2,20,2))
  # Use robust aggregate; validation is a screen, not a certificate.
  err0=float(np.median(np.linalg.norm(field(p0[80:],vt,prior)-vobs,axis=-1)))
  err1=float(np.median(np.linalg.norm(field(p0[80:],vt,fit)-vobs,axis=-1)))
  adopt=bool(err0-err1>max(.5*noise,.015) and err1<.9*err0)
  row.update(feedback_error=predict_error(fit,true,chk),true=true.tolist(),prior=prior.tolist(),fit=fit.tolist(),param_error=(fit-true).tolist(),
             withheld_prior_px=err0,withheld_fit_px=err1,adopt=adopt,selected_error=predict_error(fit if adopt else prior,true,chk))
 return row

def systematic(seed,clock_bias,k2):
 rng=np.random.default_rng(seed)
 true=np.array([41.26875,.1,.002,-.075]);prior=true+np.array([.2,.2,.002,.075])
 p=np.column_stack((rng.uniform(-2850,2850,100),rng.uniform(-1900,1900,100)))
 t=np.array([20.,40.,60.]); noise=.05
 obs=field(p,t*(1+clock_bias),true,k2)+rng.normal(0,noise,(3,100,2))
 p0=p+rng.normal(0,noise,p.shape);fit,diag=estimate(p0[:80],obs[:,:80],t,prior,noise)
 if fit is None:return dict(seed=seed,clock_bias=clock_bias,k2=k2,adopt=False,**diag)
 vt=np.array([60.,90.]);vobs=field(p[80:],vt*(1+clock_bias),true,k2)+rng.normal(0,noise,(2,20,2))
 err0=float(np.median(np.linalg.norm(field(p0[80:],vt,prior)-vobs,axis=-1)))
 err1=float(np.median(np.linalg.norm(field(p0[80:],vt,fit)-vobs,axis=-1)))
 adopt=bool(err0-err1>max(.5*noise,.015) and err1<.9*err0)
 chk=roi_grid(50,1,19)
 p95=float(np.percentile(np.linalg.norm(field(chk,[300],fit)-field(chk,[300],true,k2),axis=-1),95))
 return dict(seed=seed,clock_bias=clock_bias,k2=k2,adopt=adopt,true_300s_p95=p95,withheld_prior_px=err0,withheld_fit_px=err1)
def main():
 rows=[case(*a) for a in itertools.product(range(5),(5,15,30,60),(.05,.2,.5),(-.075,.075),(False,True))]
 valid=[r for r in rows if r['gate']=='conditional_fit']
 summary=[]
 for b,n,w in itertools.product((5,15,30,60),(.05,.2,.5),(False,True)):
  a=[r for r in rows if (r['baseline'],r['noise'],r['outliers'])==(b,n,w)]
  v=[r for r in a if 'feedback_error'in r]
  summary.append(dict(baseline=b,noise=n,outliers=w,accepted=len(v),count=len(a),prior_p95=float(np.median([x['prior_error'] for x in a])),feedback_p95_median=float(np.median([x['feedback_error'] for x in v])) if v else None,feedback_p95_worst=max([x['feedback_error'] for x in v],default=None),improved=sum(x['feedback_error']<x['prior_error'] for x in v),adopted=sum(x['adopt'] for x in v),false_adopt=sum(x['adopt'] and x['feedback_error']>x['prior_error'] for x in v),selected_median=float(np.median([x['selected_error'] for x in v])) if v else None))
 # Independent full-frame/APS-C long trajectory compared on accepted 60s cases.
 examples=[]
 for r in valid:
  if r['baseline']==60 and r['noise']==.05 and not r['outliers'] and r['adopt']:
   for roi in (1,2/3):
    true=np.array(r['true'])
    examples.append(dict(seed=r['seed'],k=r['k'],roi=roi,prior=trail_compare(true,r['prior'],roi),feedback=trail_compare(true,r['fit'],roi),oracle=trail_compare(true,true,roi)))
 # Coverage negative and known missing calibration inputs.
 p=np.column_stack((np.linspace(-200,200,30),np.linspace(-100,100,30)))
 _,bad=estimate(p,np.zeros((3,30,2)),[5,10,15],[41,0,0,0],.05)
 if bad['gate']!='insufficient_field_coverage':raise AssertionError('coverage gate')
 # Model mismatch: actual extra quartic radial term is not modeled in fit.
 # Also clock systematic error is not independently observable from these data.
 r0=field(roi_grid(50,1,9),[0],[41.26875,0,0,0])[0]
 if np.max(abs(r0-roi_grid(50,1,9)))>1e-8:raise AssertionError('roundtrip')
 if np.max(abs(field(roi_grid(50,1,9),[10],[41.26875,.2,0,0])-motion(roi_grid(50,1,9),[10],41.26875,50,False,.2)))>1e-7:raise AssertionError('pinhole regression')
 systematics=[systematic(*a) for a in itertools.product(range(5),(0,.01,.02),(0,.15))]
 out=dict(scope='synthetic pre-shot motion feedback, no actual camera',rows=rows,summary=summary,examples=examples,negative=bad,systematics=systematics)
 pathlib.Path('results/M2-41-feedback.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('accepted',len(valid),'/',len(rows))
 for s in summary:print(s)
 for a in examples:print(a)
 for a in systematics:print(a)
if __name__=='__main__':main()
