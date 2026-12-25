"""Offline optimized exposure planner; signed sampled stress, not hardware control."""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from .model import geometry,PIXEL_UM
from .joint_budget import motion,pose,PROFILES,BUDGET
from .rigid_limit import roi_grid,minimax,sensor_coordinates,pair_trail_lower
from .row_joint_budget import window_bounds,masked_support
from .exposure_planner import DEFAULT_DURATIONS

def path(p,t,dec,focal,roll,seconds,method):
    if method=='midpoint_minimax':
        nodes=np.array([-seconds/2,0.,seconds/2])
        q=motion(p,nodes,dec,focal,False,roll,pole_crossing=True)
        fits=[minimax(p,frame) for frame in q]
        tr=np.stack([np.interp(t,nodes,[f[0][j] for f in fits]) for j in (0,1)],axis=-1)
        a=np.interp(t,nodes,np.unwrap([f[1] for f in fits]))
        return tr,a
    if method=='midpoint_ls':
        return pose(p,motion(p,np.clip(t,-seconds/2,seconds/2),dec,focal,False,roll,pole_crossing=True))
    raise ValueError('unknown fit method')

def evaluate(dec,focal,seconds,roi,*,method='midpoint_minimax',profile='low',sign=1,scan_ms=30,dt=.5,ntrain=7,ncheck=12,geometry_signs=None,error_profile=None):
    if not -90<=dec<=90 or not 14<=focal<=500 or not 1<=seconds<=300 or not 0<roi<=1 or not 0<=scan_ms<=100 or not 0<dt<=.5:raise ValueError('invalid domain')
    if profile not in PROFILES or sign not in (-1,1):raise ValueError('invalid error scenario')
    v=PROFILES[profile] if error_profile is None else dict(error_profile)
    if set(v)!=set(PROFILES[profile]) or any(isinstance(x,bool) or not isinstance(x,(int,float)) or not math.isfinite(x) or x<0 for x in v.values()):raise ValueError('invalid error profile')
    p=roi_grid(focal,roi,ntrain);check=roi_grid(focal,roi,ncheck);n=len(check)
    w,h,_=geometry(focal); corners=np.array([[-w/2,-h/2],[w/2,-h/2],[-w/2,h/2],[w/2,h/2]])
    points=np.concatenate((check,corners));half=seconds/2;scan=scan_ms/1000
    t=np.linspace(-half,half,2*int(np.ceil(half/dt))+1)
    if scan:t=np.unique(np.r_[np.linspace(-half-scan/2,-half+scan/2,21),t,np.linspace(half-scan/2,half+scan/2,21)])
    q=motion(points,t,dec,focal,False)
    tr0,a0=path(p,t,dec,focal,0.,seconds,method)
    signs=(sign,sign,sign) if geometry_signs is None else tuple(geometry_signs)
    if len(signs)!=3 or any(i not in (-1,1) for i in signs):raise ValueError('invalid geometry signs')
    d=dec+signs[0]*v['dec_error']; f=focal*(1+signs[1]*v['focal_error']);roll=signs[2]*v['roll_error']
    tr1,a1=path(p,t,d,f,roll,seconds,method)
    td=np.clip(t+sign*(-v['delay']+v['clock_rate']*(t+half)+v['jitter']*np.sin(2*np.pi*.7*(t+half))),-half,half)
    if method=='midpoint_minimax':
        # Same predicted piecewise-linear path; interpolation is exact within
        # its declared time segments and avoids fitting new LPs for each sample.
        tr2=np.stack([np.interp(td,t,tr1[:,j]) for j in (0,1)],axis=-1)
        a2=np.interp(td,t,a1)
    else:tr2,a2=path(p,td,d,f,roll,seconds,method)
    radius=np.max(np.linalg.norm(p,axis=1));elapsed=t+half
    er=sign*(elapsed[:,None]/seconds*v['drift']*np.array([1.,-.5,.75])+v['osc']*np.sin(2*np.pi*.7*elapsed[:,None]+np.array([0.,.7,1.3]))*np.array([1.,.5,1.]))
    tr3=tr2+er[:,:2];a3=a2+er[:,2]/radius
    r0=sensor_coordinates(q,tr0,a0);r1=sensor_coordinates(q,tr1,a1);r2=sensor_coordinates(q,tr2,a2);r3=sensor_coordinates(q,tr3,a3)
    # Physical row window follows actual sampled star location on sensor.
    frac=np.clip((r3[:,:,1]+(h-1)/2)/(h-1),0,1)-.5
    start=window_bounds(t,t[:,None]+half-scan*frac);end=window_bounds(t,t[:,None]-half-scan*frac)
    components=[r0,r1-r0,r2-r1,r3-r2]
    widths=[masked_support(x,t,start,end) for x in components]
    total=np.sum(widths,axis=0);direct=masked_support(r3,t,start,end)
    if max(direct-total)>1e-7:raise AssertionError('triangle')
    # Common interval contained within EVERY exposure window, irrespective of row.
    lo=-half+scan/2;hi=half-scan/2
    qs=motion(check,np.array([lo,hi]),dec,focal,False)
    lower=pair_trail_lower(qs[0],qs[1])
    if lower>max(direct[:n])+1e-5:raise AssertionError('pair lower')
    optical=float(max((widths[0]+widths[1])[:n]))
    timing=float(max(widths[2][:n]));execution=float(max(widths[3][:n]));joint=float(max(total[:n]))
    # Separation between numerical model screen and framing. All check rays
    # are in the nominal midpoint ROI; final sensor-edge retention is unknown.
    return dict(geometry_lower_px=lower,geometry_px=float(max(widths[0][:n])),pose_optics_px=float(max(widths[1][:n])),
      model_px=optical,timing_px=timing,execution_px=execution,joint_px=joint,direct_px=float(max(direct[:n])),corner_px=float(max(direct[n:])),
      direct_median_px=float(np.median(direct[:n])),direct_p90_px=float(np.percentile(direct[:n],90)),
      summed_median_px=float(np.median(total[:n])),summed_p90_px=float(np.percentile(total[:n],90)),
      radial_mm=float(max(np.linalg.norm(tr3,axis=1))*PIXEL_UM/1000),roll_deg=float(max(abs(np.degrees(a3)))),
      strict_pass=bool(optical<=BUDGET[0] and timing<=BUDGET[1] and execution<=BUDGET[2] and joint<=1),
      actual_camera_verified=False)

LIMITS={'model_px':.5,'timing_px':.15,'execution_px':.35,'joint_px':1.}
def recommend(dec,focal,roi,durations=DEFAULT_DURATIONS,profile='low',method='midpoint_minimax',
              scan_ms=30,radial_limit_mm=None,roll_limit_deg=None,refine=True,geometry_corners=False):
    ds=sorted(set(float(s) for s in durations))
    if len(ds)>60 or not ds:raise ValueError('invalid duration list')
    for v in (radial_limit_mm,roll_limit_deg):
        if v is not None and (not math.isfinite(v) or v<0):raise ValueError('invalid illustrative range')
    specs=list(itertools.product((-1,1),itertools.product((-1,1),repeat=3))) if geometry_corners else [(i,None) for i in (-1,1)]
    rows=[]
    for s in ds:
        variants=[evaluate(dec,focal,s,roi,profile=profile,method=method,sign=i,geometry_signs=g,scan_ms=scan_ms) for i,g in specs]
        # Refinement of any currently passing candidate or within 0.05px of
        # all limits: take worst across both grids, never silently loosen.
        v={k:max(a[k] for a in variants) for k in LIMITS}
        refined=bool(refine and all(v[k]<=lim+.05 for k,lim in LIMITS.items()))
        if refined:
            variants.extend(evaluate(dec,focal,s,roi,profile=profile,method=method,sign=i,geometry_signs=g,scan_ms=scan_ms,dt=.25,ntrain=9,ncheck=18) for i,g in specs)
        keys=[k for k in variants[0] if k not in ('strict_pass','actual_camera_verified')]
        worst={k:max(r[k] for r in variants) for k in keys}
        blockers=[k for k,v in LIMITS.items() if worst[k]>v]
        if worst['geometry_lower_px']>.5 and 'model_px' not in blockers:blockers.append('geometry_lower_px')
        range_fail=any(l is not None and worst[k]>l for k,l in [('radial_mm',radial_limit_mm),('roll_deg',roll_limit_deg)])
        range_status='fail' if range_fail else 'pass_hypothetical' if radial_limit_mm is not None and roll_limit_deg is not None else 'unknown'
        rows.append(dict(seconds=s,**worst,refined=refined,strict_pass=not blockers,blockers=blockers,range_status=range_status))
    passed=[r['seconds'] for r in rows if r['strict_pass']]
    qualified=[r['seconds'] for r in rows if r['strict_pass'] and r['range_status']=='pass_hypothetical']
    return dict(focal_mm=focal,declination_deg=dec,roi_fraction=roi,nominal_roi_px=[round(6000*roi),round(4000*roi)],
      profile=profile,method=method,scan_ms=scan_ms,largest_strict_sample_s=max(passed,default=None),
      largest_with_hypothetical_range_s=max(qualified,default=None),real_camera_maximum_s=None,
      actual_camera_verified=False,scope='16_geometry_timing_sign_samples' if geometry_corners else 'signed_corner_samples_only',candidates=rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('--dec',type=float,required=True);p.add_argument('--focal',type=float,required=True)
    p.add_argument('--roi',type=float,default=.5);p.add_argument('--durations',type=float,nargs='+',default=DEFAULT_DURATIONS)
    p.add_argument('--profile',choices=PROFILES,default='low');p.add_argument('--method',choices=('midpoint_minimax','midpoint_ls'),default='midpoint_minimax')
    p.add_argument('--geometry-corners',action='store_true');p.add_argument('--scan-ms',type=float,default=30);p.add_argument('--radial-limit-mm',type=float);p.add_argument('--roll-limit-deg',type=float);p.add_argument('--json',type=Path)
    a=p.parse_args()
    r=recommend(a.dec,a.focal,a.roi,a.durations,a.profile,a.method,a.scan_ms,a.radial_limit_mm,a.roll_limit_deg,geometry_corners=a.geometry_corners)
    out=json.dumps(r,indent=2,allow_nan=False);print(out)
    if a.json:a.json.write_text(out+'\n')
if __name__=='__main__':main()
