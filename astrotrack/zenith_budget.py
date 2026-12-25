"""Offline axis-adaptive pose candidates and sampled joint exposure budget."""
import math
import numpy as np
from .pose_fusion import fuse, distance
from .pose_record import quat
from .model import OMEGA, geometry, PIXEL_UM
from .joint_budget import pose, image, BUDGET
from .row_joint_budget import window_bounds, masked_support
from .optimize import grid

def adaptive_fusion(*, headings=(), phone=None, **kw):
    base=fuse(phone=phone,**kw)
    if base['status']=='conflict' or phone is None:return base
    candidates=[]
    for h in headings:
        o=fuse(phone=dict(phone,heading=h),**kw)
        if o['status']=='conflict':return dict(o,heading_axis=h.get('optical_axis'))
        if 'gravity_heading' in o['candidate_bounds_deg'] and o['selected']=='gravity_heading':
            candidates.append((h.get('optical_axis'),o))
    # Multiple candidate certificates must not contradict each other.
    for i,(_,a) in enumerate(candidates):
        for _,b in candidates[i+1:]:
            if distance(quat(a['quaternion_wxyz']),quat(b['quaternion_wxyz']))>a['bound_deg']+b['bound_deg']+1e-8:
                return dict(base,status='conflict',selected=None,quaternion_wxyz=None,bound_deg=None,conflicts=['heading_axis_conflict'])
    if candidates:
        axis,o=min(candidates,key=lambda z:z[1]['bound_deg'])
        if base['bound_deg'] is None or o['bound_deg']<base['bound_deg']:
            return dict(o,heading_axis=axis)
    return dict(base,heading_axis=None)

def project(p,t,r,focal,latitude):
    _,_,f=geometry(focal)
    a=np.radians(latitude); axis=r.inv().apply([0.,np.cos(a),np.sin(a)])
    u=np.column_stack((p/f,np.ones(len(p))))
    th=-OMEGA*np.asarray(t)[:,None,None]; cs=np.cos(th);sn=np.sin(th)
    v=u[None,:,:]*cs+np.cross(axis,u)[None,:,:]*sn+axis[None,None,:]*(u@axis)[None,:,None]*(1-cs)
    if np.any(v[...,2]<=0):raise ValueError('nonforward_projection')
    return f*v[...,:2]/v[...,2,None]

def evaluate(truth,estimated,focal,seconds,*,latitude=35.,scan_ms=30.,dt=.25,
             delay=.02,clock_rate=.0002,jitter=.005,drift=.05,osc=.025,focal_fraction=.002):
    """Ground truth available in a simulation only. Sampled center ROI budget.
    Timing includes rolling windows, delayed clock and rate; geometry and
    calibration include focal scale; execution is illustrative, not an IBIS model."""
    if not 0<=scan_ms<=100 or not 0<seconds<=120 or not 0<dt<=.5:raise ValueError('unsupported timing')
    p,c,k=grid(focal,False,17); pc=p[c]; n=len(pc); points=np.concatenate((pc,p[k]))
    scan=scan_ms/1000
    t=np.linspace(0,seconds,round(seconds/dt)+1)
    if scan:t=np.unique(np.r_[np.linspace(-scan/2,scan/2,31),t,np.linspace(seconds-scan/2,seconds+scan/2,31)])
    q=project(points,t,truth,focal,latitude)
    tr0,a0=pose(pc,q[:,:n]); geometry_fit=image(points,tr0,a0)
    tr1,a1=pose(pc,project(pc,t,estimated,focal*(1+focal_fraction),latitude)); predicted=image(points,tr1,a1)
    td=np.clip(t-delay+clock_rate*t+jitter*np.sin(2*np.pi*.7*t),0,seconds)
    tr2,a2=pose(pc,project(pc,td,estimated,focal*(1+focal_fraction),latitude)); timed=image(points,tr2,a2)
    radius=np.max(np.linalg.norm(pc,axis=1))
    er=t[:,None]/seconds*drift*np.array([1.,-.5,.75])
    er+=osc*np.sin(2*np.pi*.7*t[:,None]+np.array([0.,.7,1.3]))*np.array([1.,.5,1.])
    executed=image(points,tr2+er[:,:2],a2+er[:,2]/radius)
    direct=q-executed; _,h,_=geometry(focal)
    frac=np.clip((points[None,:,1]+direct[:,:,1]+(h-1)/2)/(h-1),0,1)-.5
    start=window_bounds(t,t[:,None]-scan*frac)
    end=window_bounds(t,t[:,None]-seconds-scan*frac)
    comp=[q-geometry_fit,geometry_fit-predicted,predicted-timed,timed-executed]
    # Bounds for the piecewise-linear sampled trajectories; not a continuous
    # hardware certificate. Sum the separate geometric and pose-scale widths.
    widths=[masked_support(x,t,start,end) for x in comp]
    total=np.sum(widths,axis=0); joint=masked_support(direct,t,start,end)
    if np.max(joint-total)>1e-7:raise AssertionError('triangle failure')
    maxima=[float(np.max(b[:n])) for b in widths]
    optical=float(np.max((widths[0]+widths[1])[:n])); timing=maxima[2]; execution=maxima[3]
    strict=bool(optical<=BUDGET[0] and timing<=BUDGET[1] and execution<=BUDGET[2] and max(total[:n])<=1)
    return dict(geometry_px=maxima[0],pose_focal_px=maxima[1],model_px=optical,timing_px=timing,
      execution_px=execution,summed_px=float(max(total[:n])),direct_center_px=float(max(joint[:n])),
      direct_corner_px=float(max(joint[n:])),strict_pass=strict,range_status='unknown',
      radial_demand_mm=float(np.max(np.linalg.norm(tr2,axis=1))*PIXEL_UM/1000),actual_camera_verified=False)
