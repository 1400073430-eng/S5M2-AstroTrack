"""Offline tri-source optical pose + pre-shot feedback fusion.
No direct camera interfaces or actuator commands. All evidence is synthetic.
"""
import json,pathlib,sys,itertools,math
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.optimize import least_squares
from astrotrack.pose_fusion import fuse,align,angular,UP
from astrotrack.pose_record import quat,wxyz
from astrotrack.rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from astrotrack.joint_budget import support
from scripts.run_lensfun_reference import predict
from scripts.run_panasonic_l_catalog import PROFILES
SID='M245-synthetic';T=10**9
def pole(lat):
 t=np.radians(lat);return np.array([0,np.cos(t),np.sin(t)])
def local_axis(dec,roll):
 d,r=np.radians([dec,roll]);return np.array([np.cos(d)*np.sin(r),-np.cos(d)*np.cos(r),np.sin(d)])
def angle_params(axis):
 axis=np.array(axis,float);return np.degrees(np.array([np.arcsin(np.clip(axis[2],-1,1)),np.arctan2(axis[0],-axis[1])]))
def perturb(rng,r,b):
 v=rng.normal(size=3);v/=np.linalg.norm(v)
 return Rotation.from_rotvec(v*np.radians(b))*r
def orient_stage(l,seed,scenario,dec,roll):
 rng=np.random.default_rng(seed)
 lat=35.;truth=Rotation.from_rotvec(pole(lat)*.8)*align(local_axis(dec,roll),pole(lat))
 phone=perturb(rng,truth,.20);star=perturb(rng,truth,.018)
 grav=perturb(rng,Rotation.identity(),.04).apply(truth.inv().apply(UP))
 one=dict(session_id=SID,sample_ns=T,time_radius_ns=1000000,calibration_valid=True)
 p=dict(one,frame='camera_to_enu_true',quaternion_wxyz=wxyz(phone),bound_deg=.5)
 g=dict(one,frame='camera_optical_up',static_valid=True,vector=grav.tolist(),bound_deg=.15)
 s=dict(one,frame='camera_to_enu_true',quaternion_wxyz=wxyz(star),bound_deg=.04,independent_reference=True)
 direct=star.inv().apply(pole(lat)) # same synthetic WCS solved pole, not independent source
 source_lat=lat+.0005; clock=True
 if scenario=='stale_phone':p['sample_ns']=T-500000000
 if scenario=='no_phone_attitude':p=None
 if scenario=='phone_unavailable':p=None;source_lat=None
 if scenario=='no_gravity':g=None
 if scenario=='no_wcs':s=None;direct=None
 if scenario=='gravity_only':p=s=direct=None
 if scenario=='no_gps':source_lat=None
 if scenario=='gps_and_wcs_missing':source_lat=None;s=direct=None
 if scenario=='phone_conflict':p['quaternion_wxyz']=wxyz(perturb(rng,truth,5.0))
 if scenario=='gravity_conflict':g['vector']=perturb(rng,Rotation.identity(),5.).apply(truth.inv().apply(UP)).tolist()
 if scenario=='clock_missing':clock=False
 if scenario=='wcs_axis_conflict':direct=perturb(rng,Rotation.identity(),2.).apply(direct)
 if scenario=='stale_wcs':s['sample_ns']=T-500000000;direct=None
 if not clock:return dict(status='blocked',reason='missing_independent_relative_time'),truth
 pose=fuse(session_id=SID,target_ns=T,angular_rate_bound_deg_s=.1,phone=p,gravity=g,star=s)
 if pose['status']=='conflict':return dict(status='blocked',reason='pose_source_conflict',pose=pose),truth
 axis=None; bound=None; selected=None
 if pose['status']=='conditional_pose' and source_lat is not None:
  axis=quat(pose['quaternion_wxyz']).inv().apply(pole(source_lat));bound=pose['bound_deg']+.002;selected=pose['selected']
 if direct is not None:
  if axis is not None and angular(axis,direct)>bound+.04:return dict(status='blocked',reason='wcs_axis_conflict',pose=pose),truth
  # Same WCS source used exactly once; use direct celestial pole for lower
  # bound or GPS-missing fallback. Absolute ENU/site stays unknown if GPS absent.
  if axis is None or bound>.04:
   axis=direct;bound=.04;selected='wcs_celestial_axis'
 if axis is None:return dict(status='blocked',reason='no_observable_celestial_axis',pose=pose),truth
 return dict(status='conditional',axis=axis.tolist(),axis_bound=bound,selected=selected,pose=pose,site_available=source_lat is not None,actual_camera_verified=False,axis_error=angular(axis,local_axis(dec,roll))),truth
def feedback(l,seed,scenario,dec,roll,orient):
 rng=np.random.default_rng(seed+10000)
 abc=l['abc'];f=l['focal'];lf=math.log(f/50)
 truth=np.array([dec,roll,lf+.002,1.08])
 target=angle_params(orient['axis']);prior=np.array([*target,lf,1.])
 if scenario=='lens_unknown':return dict(status='blocked',reason='lens_profile_unverified')
 if scenario=='preshot_missing':return dict(status='prior_only',selected=prior.tolist(),true=truth.tolist(),reason='missing_preview')
 p=np.column_stack((rng.uniform(-2850,2850,120),rng.uniform(-1900,1900,120)))
 noise=.05 if scenario!='preshot_noisy' else .5
 times=np.array([20.,40.,60.]);clock_error=0 if scenario!='preview_time_conflict' else .02
 if clock_error:return dict(status='blocked',reason='preview_time_witness_conflict')
 p0=p+rng.normal(0,noise,p.shape);obs=predict(p,times,abc,truth)+rng.normal(0,noise,(3,len(p),2))
 if scenario=='preshot_outliers':
  bad=rng.choice(90,15,False);obs[-1,bad]+=rng.uniform(-20,20,(15,2))
 # Strong axis prior is one source certificate, not an extra WCS vote.
 # Convert angular bound to residual units via generous 0.5px regularizer;
 # independent holdout determines adoption. Profile strength/focal priors.
 b=max(orient['axis_bound'],.01)
 def fun(x):
  r=(predict(p0[:90],times,abc,x)-obs[:,:90]).ravel()
  prior_terms=np.array([(x[0]-prior[0])/b,(x[1]-prior[1])/max(b/abs(np.cos(np.radians(prior[0]))),.01),(x[2]-lf)/.01,(x[3]-1)/.2])*.05
  return np.r_[r,prior_terms]
 lo=prior+[-2,-5,-.08,-.8];hi=prior+[2,5,.08,.8]
 lo[0]=max(lo[0],-89.9);hi[0]=min(hi[0],89.9)
 opt=least_squares(fun,prior,bounds=(lo,hi),loss='soft_l1',f_scale=max(.1,2.5*noise),x_scale=[1,1,.01,.1],max_nfev=100)
 fit=opt.x
 held=predict(p[90:],[60,90],abc,truth)+rng.normal(0,noise,(2,30,2))
 v0=float(np.median(np.linalg.norm(predict(p0[90:],[60,90],abc,prior)-held,axis=-1)))
 v1=float(np.median(np.linalg.norm(predict(p0[90:],[60,90],abc,fit)-held,axis=-1)))
 consistent=angular(local_axis(fit[0],fit[1]),orient['axis'])<=b+.05
 accept=bool(opt.success and v0-v1>max(.015,.5*noise) and v1<.9*v0 and consistent)
 return dict(status='feedback' if accept else 'prior_only',selected=(fit if accept else prior).tolist(),true=truth.tolist(),prior=prior.tolist(),candidate=fit.tolist(),held_prior=v0,held_feedback=v1,consistent=consistent)
def trail(l,params,true,roi,Tsec=300):
 p=roi_grid(l['focal'],roi,7);v=roi_grid(l['focal'],roi,18);t=np.linspace(-Tsec/2,Tsec/2,301)
 qq=predict(p,t[[0,len(t)//2,-1]],l['abc'],params);fits=[minimax(p,x) for x in qq]
 tr=np.stack([np.interp(t,t[[0,len(t)//2,-1]],[z[0][i] for z in fits]) for i in (0,1)],axis=-1)
 a=np.interp(t,t[[0,len(t)//2,-1]],np.unwrap([z[1] for z in fits]))
 actual=predict(v,t,l['abc'],true);_,u=support(sensor_coordinates(actual,tr,a)-v)
 lo=pair_trail_lower(actual[0],actual[-1])
 return dict(max_px=float(max(u)),p90_px=float(np.percentile(u,90)),pair_lower=lo)
def run(l,seed,scenario,dec,roll):
 o,_=orient_stage(l,seed,scenario,dec,roll)
 row=dict(model=l['model'],focal=l['focal'],seed=seed,scenario=scenario,dec=dec,roll=roll,orientation=o)
 if o['status']!='conditional':return row
 q=feedback(l,seed,scenario,dec,roll,o);row['preview']=q
 if q['status']=='blocked':return row
 p=roi_grid(l['focal'],1,19);truth=q['true']
 prior=q.get('prior',q['selected'])
 def err(x):return float(np.percentile(np.linalg.norm(predict(p,[300],l['abc'],x)-predict(p,[300],l['abc'],truth),axis=-1),95))
 row.update(prior_p95=err(prior),selected_p95=err(q['selected']))
 if seed==0 and scenario in ('normal','no_wcs','no_gps') and dec==41.26875:
  row['full']=trail(l,q['selected'],truth,1)
  row['apsc']=trail(l,q['selected'],truth,2/3)
 return row
def main():
 lenses=[next(x for x in PROFILES if x['model']==m and x['focal']==f) for m,f in [('Lumix S 35/F1.8',35),('Lumix S 50/F1.4',50),('LUMIX S 100mm F2.8 MACRO',100),('LUMIX S 28-200/F4-7.1',200)]]
 scenarios=['normal','stale_phone','no_phone_attitude','phone_unavailable','no_gravity','no_wcs','gravity_only','no_gps','gps_and_wcs_missing','phone_conflict','gravity_conflict','clock_missing','wcs_axis_conflict','stale_wcs','lens_unknown','preshot_missing','preshot_noisy','preshot_outliers','preview_time_conflict']
 rows=[run(l,s,c,d,r) for l,s,c,(d,r) in itertools.product(lenses,range(3),scenarios,[(41.26875,0),(0,30),(75,90)])]
 summary=[]
 for c in scenarios:
  a=[x for x in rows if x['scenario']==c];v=[x for x in a if 'selected_p95'in x]
  summary.append(dict(scenario=c,count=len(a),conditional=len(v),blocked=len(a)-len(v),feedback=sum(x['preview']['status']=='feedback' for x in v),prior_only=sum(x['preview']['status']=='prior_only' for x in v),p95_median=float(np.median([x['selected_p95'] for x in v])) if v else None,prior_median=float(np.median([x['prior_p95'] for x in v])) if v else None,feedback_worse=sum(x['selected_p95']>x['prior_p95']+1e-8 for x in v),blocked_reasons=sorted(set(x['orientation'].get('reason') or x.get('preview',{}).get('reason') for x in a if 'selected_p95'not in x))))
 out=dict(scope='synthetic integrated prior and preview feedback. no hardware control or certification',summary=summary,rows=rows)
 pathlib.Path('results/M2-45-sensor-preshot.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 for x in summary:print(x,flush=True)
 print('rows',len(rows))
if __name__=='__main__':main()
