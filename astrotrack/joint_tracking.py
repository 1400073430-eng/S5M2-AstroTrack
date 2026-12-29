"""Center-first offline motion planning. Synthetic trajectories only."""
from dataclasses import dataclass
from itertools import product
import math

import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter

from astrotrack.field_profile import CHANNELS, DEFAULT, PITCH, REFERENCE, ALTERNATE_SPAN, axes, demand
from astrotrack.center_tracking import (CENTER, LIMITS, PIXEL_UM, PROFILES, infer, require, sensor_prior)
from astrotrack.joint_budget import rotate, support
from astrotrack.optimize import weighted_fit
from astrotrack.rigid_limit import minimax, roi_grid, sensor_coordinates
from astrotrack.lens_projection import project
from astrotrack.placement import refine, trail_upper
from astrotrack.star_prediction import infer as infer_common

PHOTO_SPAN = ALTERNATE_SPAN
NOMINAL_SPAN = CHANNELS[0,2]-CHANNELS[1,2]
RAD_TO_MDEG = 180000/math.pi
VERTICES = np.array(list(product((-1.,1.),repeat=3)))
GEOMETRIES = (float(NOMINAL_SPAN),float(PHOTO_SPAN))
SCALE = float(np.linalg.norm(CENTER))
NUMERICAL_RESERVE = .0001  # px, not a certificate for the continuous field
MAX_TRANSLATION_UM = 1300  # M2-69 simulation radius from neutral, not a mechanical stop.


def travel_limits(lens, radius):
    """One fixed simulation card plus any further restrictions."""
    require(lens.get("bis_mode","linked")=="linked","unsupported simulated mode")
    result = {"linked": axes(lens["focal"],radius)}
    if "scenario_caps" in lens:
        cap=np.asarray(lens["scenario_caps"],float)
        require(cap.shape==(3,) and np.isfinite(cap).all() and min(cap)>0,
                "invalid scenario limits")
        result["scenario"]=cap.tolist()
    return result


def decode(channels, span=NOMINAL_SPAN):
    """Arm spacing in um, common-mode Y evaluated at the optical axis."""
    require(np.isfinite(span) and span>0, "invalid lever spacing")
    a1,a2,b = np.asarray(channels).T
    angle = (a1-a2)/span
    y = (a1+a2)/2 - angle*(CHANNELS[0,2]+CHANNELS[1,2])/2
    x = b-angle*CHANNELS[2,2]
    return np.column_stack((x,y,angle))


def residual_gains(span):
    """Worst effect per micrometre of independent A1, A2 and B error."""
    vertices=decode(VERTICES,span)
    radial=np.hypot(vertices[:,0],vertices[:,1])
    turn=abs(vertices[:,2])
    center=2*max(radial+(SCALE+1)*PITCH*turn)/PITCH
    return (np.max(abs(vertices),axis=0),float(max(radial)),
            float(max(radial+REFERENCE*turn)),float(center))


@dataclass
class Motion:
    t: np.ndarray
    channels: np.ndarray  # equivalent displacement in um, NOT device codes

    def pose(self,span=NOMINAL_SPAN):
        return decode(self.channels,span)

    def knots(self):
        pose = self.pose()
        return np.column_stack((self.t,pose[:,:2],np.degrees(pose[:,2]),self.channels)).tolist()


def prepare(data, *, precision=False):
    phase = data["phase_ms"]
    require(type(phase) in (float,int) and 0<=phase<=500,"invalid phase")
    profile = next((l for l in PROFILES if l["model"]==data["model"]
                    and l["focal"]==data["focal_mm"]),None)
    require(profile is not None,"no_exact_profile")
    require(data.get("roll_locked",False) is False,"roll unavailable for this XYR planner")
    lens = dict(profile,pixel_ratio=PITCH/PIXEL_UM,bis_mode=data.get("bis_mode","linked"))
    prior,bound = sensor_prior(data,lens)
    z,feedback = (infer_common if precision else infer)(data,lens,prior,bound)
    return lens,z,feedback


def fit_center(ref,targets,spans):
    """Fit one channel vector to one or more projected fields, with finite rotation."""
    tr,a = weighted_fit(ref,targets[0],np.ones(len(ref)))
    k = np.repeat(NOMINAL_SPAN/np.asarray(spans),len(ref))
    # Decoding the same differential at a different spacing changes roll AND translation.
    bias = (1-k[:,None])*np.array([CHANNELS[2,2],CHANNELS[:2,2].mean()])/PITCH
    observed = np.vstack(targets)
    points = np.tile(ref,(len(spans),1))
    # Scale all variables to pixels. Add the worst violated constraint at each pass.
    def err(x):
        return rotate(points,k*x[2]/SCALE)+x[:2]+bias*(x[2]/SCALE)-observed
    x = np.array([*tr,a*SCALE,0.])
    norm = np.linalg.norm(err(x),axis=1)
    if max(norm)<1e-9:
        return np.r_[tr*PITCH,a]
    active = np.argpartition(norm,-12)[-12:]
    for _ in range(8):
        p,q = points[active],observed[active]
        kr,shift = k[active],bias[active]
        def constraints(z):
            v=rotate(p,kr*z[2]/SCALE)+z[:2]+shift*(z[2]/SCALE)-q
            return z[3]-np.linalg.norm(v,axis=1)
        def jac(z):
            r=rotate(p,kr*z[2]/SCALE)
            v=r+z[:2]+shift*(z[2]/SCALE)-q
            v/=np.maximum(np.linalg.norm(v,axis=1,keepdims=True),1e-14)
            angular=kr*(v[:,0]*r[:,1]-v[:,1]*r[:,0])-np.sum(v*shift,axis=1)
            return np.column_stack((-v,angular/SCALE,np.ones(len(v))))
        x[3]=max(norm)
        res=minimize(lambda z:z[3],x,jac=lambda z:np.array([0.,0.,0.,1.]),
                     method="SLSQP",constraints=dict(type="ineq",fun=constraints,jac=jac),
                     options=dict(ftol=1e-10,maxiter=60))
        x=res.x
        norm=np.linalg.norm(err(x),axis=1)
        # SLSQP can report a positive directional derivative at the solution.
        # Before falling back to a single-span polygon, retain this candidate
        # only if *every* point and span satisfies its epigraph to 1e-7 px.
        # The complete path must still pass the independent dense checks.
        if (res.success or res.status==8) and np.all(np.isfinite(x)) and max(norm)<=x[3]+1e-7:
            return np.r_[x[:2]*PITCH,x[2]/SCALE]
        active=np.union1d(active,np.argpartition(norm,-12)[-12:])
        if not res.success:
            break
    # A failed nonlinear fit may still have a valid polygonal alternative.
    tr,a=minimax(ref,targets[0])
    return np.r_[tr*PITCH,a]


def grid_at_start(ref,pose):
    return rotate(ref,pose[2])+pose[:2]/PITCH


def axis_crossings(lens,z,seconds,p):
    """Stars whose projected rays cross the optical axis during this exposure."""
    rays=project(np.zeros((1,2)),np.linspace(0,-seconds,17),lens,z)[:,0]
    return np.clip(rotate(rays-p[:2]/PITCH,-p[2]),-CENTER,CENTER)


STARTS={"balanced":(1,1,1),"neutral":(0,0,0),"roll_only":(0,0,1),"xy_only":(1,1,0)}


def design(lens,z,seconds,strategy,spans):
    """Reproject the *actual* central rectangle after every start-position change."""
    grid=roi_grid(lens["focal"],.5,25)
    first=np.zeros(3)
    # For a fixed relative path the negative midrange is minimax independently
    # for each channel. Refit after decoding to account for the shifted field.
    def positions():
        targets=[]
        initial_poses=[decode((first@CHANNELS.T)[None],s)[0] for s in spans]
        ref=np.vstack([grid]+[axis_crossings(lens,z,seconds,p) for p in initial_poses])
        for initial in initial_poses:
            targets.append(project(grid_at_start(ref,initial),[seconds/2,seconds],lens,z))
        return np.vstack([first]+[fit_center(ref,q,spans) for q in zip(*targets)])@CHANNELS.T

    mask=np.asarray(STARTS[strategy])
    if mask.any():
        for _ in range(4):
            abc=positions()
            offset=(abc.min(axis=0)+abc.max(axis=0))/2
            change=decode(offset[None])[0]*mask
            first-=change
            if max(abs(change@CHANNELS.T))<.001:
                break
    start,mid,end=positions()
    # The smooth target passes through the three fits. Only sampled linear
    # segments are issued to the offline replay and checked for travel.
    t=np.linspace(0,seconds,2*math.ceil(seconds/4)+1)
    u=(t/seconds)[:,None]
    channels=start+u*(end-start)+4*u*(1-u)*(mid-(start+end)/2)
    return Motion(t,channels)


def replay_center(lens,z,motion,*,span=NOMINAL_SPAN,grid=33,dt=.25,quick=False,full=False,
                  precision=False,projector=project):
    """Replay the same knots. The distortion map is in optical, not shifted, coordinates."""
    p=motion.pose(span)
    t=motion.t if quick else np.union1d(motion.t,np.linspace(0,motion.t[-1],math.ceil(motion.t[-1]/dt)+1))
    ref=roi_grid(lens["focal"],1 if full else .5,grid)
    xy=np.column_stack([np.interp(t,motion.t,col) for col in p[:,:2].T])/PITCH
    a=np.interp(t,motion.t,p[:,2])
    def widths(stars):
        q=projector(grid_at_start(stars,p[0]),t,lens,z)
        hist=sensor_coordinates(q,xy,a)-stars
        return trail_upper(hist) if precision else support(hist)[1]
    if full:
        return float(max(widths(ref)))
    # The PTLens radial term can produce a narrow maximum near the optical
    # axis. A uniform grid alone missed it in a 50 mm stress test.
    rays=axis_crossings(lens,z,t[-1],p[0])
    values=widths(np.vstack((ref,rays)))
    field=values[:len(ref)].reshape(grid,grid)
    peaks=np.flatnonzero(field==maximum_filter(field,size=3))
    seeds=ref[peaks[np.argsort(values[peaks])[-8:]]]
    seeds=np.vstack((seeds,rays[np.argmax(values[len(ref):])]))
    best=float(max(values))
    if quick:
        return best
    # Re-evaluate all instants on a successively finer 3x3 stencil.
    unit=np.array(list(product((-1.,0.,1.),repeat=2)))
    for level in range(1,7):
        step=2*CENTER/((grid-1)*2**level)
        probe=np.clip(seeds[:,None,:]+unit*step,-CENTER,CENTER)
        v=widths(probe.reshape(-1,2)).reshape(len(seeds),-1)
        seeds=probe[np.arange(len(seeds)),v.argmax(axis=1)]
        best=max(best,float(v.max()))
    return best


def envelope(lens,motion,radius,phase_ms,*,channel_caps=None,spans=GEOMETRIES):
    """Simultaneous XYR guard, direct channel limits, coverage and error sensitivity."""
    branches=travel_limits(lens,radius)
    limits=np.array(list(branches.values()),float)
    require(np.all(limits>0) and radius-REFERENCE>1,"no image circle margin")
    limits[:,2]/=RAD_TO_MDEG
    # User-supplied symmetric ceilings are optional. Otherwise report only demand.
    peaks=np.max(abs(motion.channels),axis=0)
    dt=np.diff(motion.t)
    require(len(spans)>0 and len(dt)>0 and np.all(dt>0) and np.isfinite(dt).all()
            and np.isfinite(peaks).all(),"invalid motion")
    rates=np.max(abs(np.diff(motion.channels,axis=0))/dt[:,None],axis=0)
    out=dict(channel_peaks_um=peaks.tolist(),channel_peak_rate_um_s=rates.tolist(),
             travel_limits_um_um_mdeg=branches,translation_limit_um=MAX_TRANSLATION_UM,
             peak_translation_um=0.,
             limit_model="axis_ranges_and_rotated_corners",joint_limit_verified=False,
             radius_required_um=0.,phase_px=0.,spacing_bound_px=0.)
    axis_limits=limits.min(axis=0)
    axis_peaks=np.zeros(3)
    room=math.inf
    if channel_caps is not None:
        ceiling=np.asarray(channel_caps,float)
        require(ceiling.shape==(3,) and np.isfinite(ceiling).all() and min(ceiling)>0,
                "invalid channel ceilings")
        room=float(min(ceiling-peaks))
        out["channel_fraction"]=float(max(peaks/ceiling))
    nominal=motion.pose()
    for span in spans:
        p=motion.pose(span)
        # Includes the initial preload. Norm is convex between linear knots.
        peak=float(np.hypot(p[:,0],p[:,1]).max())
        # Check individual ranges at each knot and actual rotated corners.
        axis_peaks=np.maximum(axis_peaks,np.max(abs(p),axis=0))
        _,r=demand(p[:,:2]/PITCH,p[:,2])
        speed=np.diff(p,axis=0)/dt[:,None]
        rate=np.linalg.norm(speed[:,:2],axis=1)/PITCH+(SCALE+1)*abs(speed[:,2])
        delta=p-nominal
        def gain(v,arm):
            return np.linalg.norm(v[:,:2],axis=1)+arm*abs(v[:,2])
        # Bound the difference of two samples on fixed incident rays.
        error=2*float(max(gain(delta,(SCALE+1)*PITCH)))/PITCH
        axes,radial,corner,per_um=residual_gains(span)
        # Each spacing has its own optical replay, so spacing is already
        # included in model_px. Reserve the execution bucket for residuals.
        room=min(room,LIMITS[2]/per_um,
                 (MAX_TRANSLATION_UM-peak)/radial,
                 float(min((axis_limits-np.max(abs(p),axis=0))/axes)),
                 float((radius-r)/corner))
        out["peak_translation_um"]=max(out["peak_translation_um"],peak)
        out["radius_required_um"]=max(out["radius_required_um"],r)
        out["phase_px"]=max(out["phase_px"],2*float(max(rate))*phase_ms/1000)
        out["spacing_bound_px"]=max(out["spacing_bound_px"],error)
    out["conditional_channel_tolerance_um"]=max(0.,float(room))
    out["axis_fractions"]=(axis_peaks/axis_limits).tolist()
    out["max_axis_fraction"]=max(out["axis_fractions"])
    out["worst_xy_um_roll_mdeg"]=(axis_peaks*[1,1,RAD_TO_MDEG]).tolist()
    out["translation_fraction"]=out["peak_translation_um"]/MAX_TRANSLATION_UM
    out["peak_xy_um_roll_mdeg"]=(np.max(abs(nominal),axis=0)*[1,1,RAD_TO_MDEG]).tolist()
    return out


def assess(lens,z,feedback,motion,radius,phase_ms,spans,quick=False,channel_caps=None,
           residual_um=0.,precision=False):
    stats=envelope(lens,motion,radius,phase_ms,channel_caps=channel_caps,spans=spans)
    peaks=[replay_center(lens,z,motion,span=span,quick=quick,precision=precision) for span in spans]
    reserve=feedback["chosen_center_p95_px"]*motion.t[-1]/feedback["validation_span_s"]
    model=max(peaks)+reserve+NUMERICAL_RESERVE
    checks={"center":model/LIMITS[0],"phase":stats["phase_px"]/LIMITS[1],
            "translation":stats["translation_fraction"],
            "axis":stats["max_axis_fraction"],"channel":stats.get("channel_fraction",0.),
            "circle":(stats["radius_required_um"]-REFERENCE)/(radius-REFERENCE)}
    require(np.isfinite(list(checks.values())).all(),"nonfinite assessment")
    rejected=[k for k,v in checks.items() if v>1]
    if not rejected and (stats["conditional_channel_tolerance_um"]<=0 or
                         residual_um>stats["conditional_channel_tolerance_um"]):
        rejected.append("residual_headroom")
    return dict(seconds=float(motion.t[-1]),center_px=peaks,model_px=float(model),
                validation_px=float(reserve),numerical_px=NUMERICAL_RESERVE,load=float(max(checks.values())),
                rejected=rejected,**stats)
