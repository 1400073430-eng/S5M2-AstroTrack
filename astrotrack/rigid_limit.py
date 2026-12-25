"""Pinhole geometry lower bound and offline rigid image-plane comparisons.
No actuator command or camera hardware. Uses common stars sampled at midpoint.
"""
import numpy as np
from .model import geometry,PIXEL_UM,project_motion
from .joint_budget import support
from .optimize import weighted_fit,approx_minimax,apply

def roi_grid(focal,fraction,n):
    if not 0 < fraction <= 1 or n<2:raise ValueError('invalid ROI')
    w,h,_=geometry(focal)
    x,y=np.meshgrid(np.linspace(-w*fraction/2,w*fraction/2,n),np.linspace(-h*fraction/2,h*fraction/2,n))
    return np.column_stack((x.ravel(),y.ravel()))

def pair_trail_lower(q_start,q_end):
    # Rigid transforms preserve distance independently at both endpoints.
    # | |x_i(T)-x_j(T)| - |x_i(0)-x_j(0)| | <= |trail_i|+|trail_j|.
    # No assumption about zero initial offset, rotation, or midpoint anchoring.
    a=np.linalg.norm(q_start[:,None]-q_start[None,:],axis=-1)
    b=np.linalg.norm(q_end[:,None]-q_end[None,:],axis=-1)
    return float(np.max(np.abs(a-b))/2)

def ls(ref,target):
    return weighted_fit(ref,target,np.ones(len(ref)))

def minimax(ref,target):
    # Local LP around exact least-squares fit, then apply actual finite rotation.
    # LP is a candidate, not proof of global minimax optimality.
    tr,a=ls(ref,target)
    base=apply(ref,tr,a)
    d,b=approx_minimax(base,target,dirs=32)
    return apply(tr[None,:],d,b)[0],a+b

def sensor_coordinates(q,tr,a):
    v=q-tr[:,None,:];c=np.cos(a)[:,None];s=np.sin(a)[:,None]
    return np.stack((c*v[:,:,0]+s*v[:,:,1],-s*v[:,:,0]+c*v[:,:,1]),axis=-1)

def evaluate(focal,dec,seconds,fraction,*,dt=.5,ntrain=9,ncheck=18):
    p=roi_grid(focal,fraction,ntrain); check=roi_grid(focal,fraction,ncheck)
    w,h,_=geometry(focal);outer=np.array([[-w/2,-h/2],[w/2,-h/2],[-w/2,h/2],[w/2,h/2]])
    v=np.concatenate([check,outer]);n=len(check)
    half=seconds/2
    t=np.linspace(-half,half,2*int(np.ceil(half/dt))+1);mid=len(t)//2
    q=np.stack([project_motion(p,t0,dec,focal) for t0 in t])
    qc=np.stack([project_motion(v,t0,dec,focal) for t0 in t])
    bound=pair_trail_lower(qc[0,:n],qc[-1,:n])
    results={}
    for method in ('start_ls','midpoint_ls','start_minimax','midpoint_minimax'):
        anchor=0 if method.startswith('start') else mid; ref=q[anchor]
        if method.endswith('_ls'):
            fits=[ls(ref,qi) for qi in q];tr=np.stack([x[0] for x in fits]);a=np.array([x[1] for x in fits])
        else:
            idx=[0,len(t)-1] if anchor==0 else [0,mid,len(t)-1]
            fits=[minimax(ref,q[i]) for i in idx];tr=np.stack([np.interp(t,t[idx],[f[0][j] for f in fits]) for j in (0,1)],axis=-1)
            a=np.interp(t,t[idx],np.unwrap([f[1] for f in fits]))
        coords=sensor_coordinates(qc,tr,a)
        lo,hi=support(coords-coords[anchor])
        if max(hi[:n])+1e-7<bound:raise AssertionError('rigid pair lower violated')
        results[method]=dict(center_sample_bound_px=float(max(hi[:n])),center_p90_px=float(np.percentile(hi[:n],90)),
           endpoint_trail_px=float(np.max(np.linalg.norm(coords[-1,:n]-coords[0,:n],axis=-1))),
           corners_bound_px=float(max(hi[n:])),max_radial_mm=float(np.max(np.linalg.norm(tr,axis=1))*PIXEL_UM/1000),
           range_span_x_mm=float(np.ptp(tr[:,0])*PIXEL_UM/1000),range_span_y_mm=float(np.ptp(tr[:,1])*PIXEL_UM/1000),
           roll_span_deg=float(np.degrees(np.ptp(a))),max_abs_roll_deg=float(np.degrees(max(abs(a)))),
           geometry_pass=bool(max(hi[:n])<=.5))
    return dict(focal=focal,dec=dec,seconds=seconds,roi_fraction=fraction,validation_points=n,
                geometry_lower_px=bound,lower_prohibits_half_px=bool(bound>.5),
                lower_prohibits_one_px=bool(bound>1),methods=results,actual_camera_verified=False)
