"""Fit and cross-check a simulated sky using a synthetic attitude prior."""
import math

import numpy as np
from scipy.optimize import least_squares

from astrotrack.model import PIXEL_UM
from astrotrack.pose_fusion import UP, align, angular, fuse
from astrotrack.pose_record import quat, phone_rotation, wxyz
from scripts.run_pixel_preshot_feedback import PROFILES, match, project
from scripts.run_sensor_preshot_fusion import angle_params, local_axis, pole

CENTER = np.array([1500., 1000.])
LIMITS = (.50, .15, .35)


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def sensor_prior(data, lens):
    require(data.get("clock_verified") is True, "independent_clock_required")
    require(data.get("static_sequence") is True, "tripod_not_verified")
    require(data.get("lens_verified") is True, "unverified_lens")
    lat = data["latitude_deg"]
    require(type(lat) in (float,int) and -90 <= lat <= 90 and
            0 <= data["latitude_error_deg"] <= .1, "bad_latitude")
    p, g = data["phone"], data["camera_up"]
    if p.get("frame") == "phone_to_enu":
        rotation, error = phone_rotation(p)
        mount = data["camera_to_phone"]
        require(mount["calibration_valid"] is True and mount["session_id"] == data["session_id"]
                and error is not None and 0 <= mount["bound_deg"] <= 2, "invalid_mount")
        p = dict(p, frame="camera_to_enu_true", bound_deg=error+mount["bound_deg"],
                 quaternion_wxyz=wxyz(rotation*quat(mount["quaternion_wxyz"])))
    fused = fuse(session_id=data["session_id"], target_ns=data["target_ns"],
                 angular_rate_bound_deg_s=data["rate_bound_deg_s"], phone=p, gravity=g)
    require(not fused["conflicts"], "phone_camera_conflict")
    require("gravity_phone" in fused["candidate_bounds_deg"], "missing_or_invalid_pose")
    # Keep phone heading, align calibrated camera Up with local vertical.
    phone = quat(p["quaternion_wxyz"])
    corrected = align(phone.apply(fused["gravity_vector"]), UP) * phone
    axis = corrected.inv().apply(pole(lat))
    bound = fused["candidate_bounds_deg"]["gravity_phone"] + data["latitude_error_deg"]
    require(bound <= 2, "axis_uncertain")
    prior = np.array([*angle_params(axis), math.log(lens["focal"]/50), 1.])
    require(abs(prior[0]) < 89., "pole_parameter_singularity")
    return prior, max(.001, bound)


def observations(data, lens, prior, *, minimum_frames=5):
    frames = data["frames"]
    require(minimum_frames in (3,5), "invalid_frame_policy")
    require(minimum_frames <= len(frames) <= 30, f"need_{minimum_frames}_to_30_frames")
    stamps = [f["sample_ns"] for f in frames]
    require(all(type(t) is int and t >= 0 for t in stamps), "invalid_frame_time")
    require(all(f["session_id"] == data["session_id"] for f in frames), "frame_session")
    require(0 <= data["target_ns"]-stamps[-1] <= 5_000_000_000, "stale_preview")
    t = np.array([(s-stamps[0])/1e9 for s in stamps])
    require(np.all(np.diff(t) > 2*data["phase_ms"]/1000) and 20 <= t[-1] <= 180,
            "bad_preview_interval")
    dets = []
    for frame in frames:
        a = np.asarray(frame["stars"], float)
        require(a.ndim == 2 and a.shape[1] == 3 and len(a) >= 30, "insufficient_detections")
        require(np.isfinite(a).all() and np.all(a[:, 2] > 0) and
                np.all(abs(a[:, :2]) <= 2*CENTER), "bad_centroid")
        dets.append(a)
    maps = [match(dets[0], d, lens, prior, dt, 1) for d,dt in zip(dets[1:],t[1:])]
    ids = sorted(set.intersection(*(set(m) for m in maps)))
    require(len(ids) >= 40, "insufficient_matches")
    x = dets[0][ids,:2]
    obs = np.array([d[[mapping[i] for i in ids],:2] for d,mapping in zip(dets[1:],maps)])
    central = np.all(abs(x) <= CENTER,axis=1)
    require(central.sum() >= 16, "insufficient_center_stars")
    # Hold back one in four in each region, and the entire final frame from fitting.
    order = np.argsort(x[:,0])
    valid = np.r_[order[central[order]][::4],order[~central[order]][::4]]
    train = np.setdiff1d(order,valid)
    return t[1:], x, obs, central, train, valid


def infer(data, lens, prior, bound, *, minimum_frames=5):
    t,x,obs,center,train,valid = observations(data,lens,prior,minimum_frames=minimum_frames)
    def errors(params, ids, stop):
        return project(x[ids], t[:stop], lens, params) - obs[:stop,ids]

    # Reject isolated moving objects and gross wrong associations before refitting.
    def fit(ids, start):
        def residual(z):
            image = errors(z,ids,-1) * np.where(center[ids],2.,1.)[None,:,None]
            axis = local_axis(*z[:2])-local_axis(*prior[:2])
            regularizer = np.r_[axis/np.radians(bound), (z[2:]-prior[2:])/[.01,.2]]
            return np.r_[image.ravel(),.05*regularizer]
        span = np.array([2.,10.,.06,.6])
        lo,hi = prior-span,prior+span
        lo[0],hi[0] = max(lo[0],-89.99),min(hi[0],89.99)
        opt = least_squares(residual,start,bounds=(lo,hi),loss="soft_l1",
                            f_scale=.12,x_scale=[1,1,.01,.1],max_nfev=100)
        require(opt.success and not opt.active_mask.any(), "unstable_solution")
        return opt.x

    z = fit(train,prior)
    keep = np.max(np.linalg.norm(errors(z,train,-1),axis=-1),axis=0) <= .5
    ids = train[keep]
    require(len(ids) >= max(15,.75*len(train)), "too_many_outliers")
    core = x[ids[center[ids]]]
    require(len(core)>=10 and len(np.unique(core>=0,axis=0))>=3 and
            np.all(np.ptp(core,axis=0)>=CENTER), "insufficient_center_coverage")
    require(np.all(np.ptp(x[ids],axis=0)>[3400,2200]), "insufficient_field_coverage")
    z = fit(ids,z)
    require(angular(local_axis(*z[:2]),local_axis(*prior[:2]))<=bound+.01, "axis_conflict")
    def check(params):
        held = np.linalg.norm(errors(params,valid,None),axis=-1)
        # Include the final time even for stars used in training.
        late = np.linalg.norm(errors(params,ids,None)[-1],axis=-1)
        central = np.r_[held[:,center[valid]].ravel(),late[center[ids]]]
        return float(np.percentile(central,95)),float(np.percentile(np.r_[held.ravel(),late],95))
    before,after = check(prior),check(z)
    require(after[0] <= .35 and after[1] <= .5, "held_out_motion_conflict")
    # Never accept a worse center fit just to improve corners.
    improved = after[0] < before[0] and after[1] <= max(.25,1.1*before[1])
    selected = z if improved else prior
    chosen = after if improved else before
    require(chosen[0] <= .35 and chosen[1] <= .5, "unreliable_prior")
    info = dict(source="star_refined" if improved else "star_checked_prior",
                tracks=len(x),inliers=len(ids),held_stars=len(valid),center_tracks=int(center.sum()),
                prior_center_p95_px=before[0],fit_center_p95_px=after[0],
                chosen_center_p95_px=chosen[0],chosen_field_p95_px=chosen[1],
                validation_span_s=float(t[-1]),axis_bound_deg=bound)
    return selected,info
