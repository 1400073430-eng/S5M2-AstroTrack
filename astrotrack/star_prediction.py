"""Common-epoch pre-shot fit. The original first-frame validation remains the budget."""
import numpy as np
from scipy.optimize import least_squares

from astrotrack.center_tracking import (angular, infer as single_anchor, local_axis,
                                        observations, project)


def _at_epoch(points, times, epoch, lens, z):
    """Undo Earth's rotation separately for each pre-shot, including lens distortion."""
    return np.stack([project(p, [epoch - t], lens, z)[0] for p, t in zip(points, times)])


def _fit(points, times, center, lens, prior, bound, initial):
    # Each first-frame centroid would otherwise contribute the same error to
    # every later residual. Eliminate the unknown epoch position of each star
    # by centering its measurements, with a robust penalty on the result.
    epoch = float(np.mean(times))
    # Count central stars twice in the quadratic regime while retaining the
    # wider field's information on focal length and the radial distortion.
    weights = np.where(center, np.sqrt(2.), 1.)[None, :, None]
    axis0 = local_axis(*prior[:2])

    def residual(z):
        common = _at_epoch(points, times, epoch, lens, z)
        centered = common - common.mean(axis=0)
        regularizer = np.r_[(local_axis(*z[:2])-axis0)/np.radians(bound),
                            (z[2:]-prior[2:])/[.01, .2]]
        return np.r_[(weights*centered).ravel(), .05*regularizer]

    span = np.array([2., 10., .06, .6])
    lo, hi = prior-span, prior+span
    lo[0], hi[0] = max(lo[0], -89.99), min(hi[0], 89.99)
    result = least_squares(residual, initial, bounds=(lo, hi), loss="soft_l1",
                           f_scale=.12, x_scale=[1, 1, .01, .1], max_nfev=50)
    if (not result.success or result.active_mask.any() or not np.isfinite(result.x).all()
            or angular(local_axis(*result.x[:2]), axis0) > bound+.01):
        return None
    return result.x


def infer(data, lens, prior, bound, *, minimum_frames=5):
    """Drop-in alternative to center_tracking.infer with the same holdout partitions."""
    baseline, info = single_anchor(data, lens, prior, bound, minimum_frames=minimum_frames)
    info.update(prediction="single_anchor",
                single_center_p95_px=info["chosen_center_p95_px"],
                single_field_p95_px=info["chosen_field_p95_px"])
    if info["source"] != "star_refined":
        return baseline, info
    t, x, obs, center, train, valid = observations(data, lens, prior, minimum_frames=minimum_frames)
    early = project(x[train], t[:-1], lens, baseline) - obs[:-1, train]
    ids = train[np.max(np.linalg.norm(early, axis=-1), axis=0) <= .5]
    # Use the fallback if the original rejection pass dropped any star. Its
    # exact inlier identities are private to the single-anchor implementation.
    if len(ids) != len(train) or len(ids) != info["inliers"]:
        return baseline, info
    times = np.r_[0., t[:-1]]
    points = np.concatenate([x[None, ids], obs[:-1, ids]])
    try:
        z = _fit(points, times, center[ids], lens, prior, bound, baseline)
        if z is None:
            return baseline, info
        errors = np.linalg.norm(project(x, t, lens, z)-obs, axis=-1)
    except (ValueError, FloatingPointError, np.linalg.LinAlgError):
        return baseline, info
    if not np.isfinite(errors).all() or np.max(errors[:-1, ids]) > .5:
        return baseline, info

    # Compare on exactly the same held stars at all times, plus every training
    # star at the last time. No fitted star positions enter the holdout residual.
    held, late = errors[:, valid], errors[-1, ids]
    central = np.r_[held[:, center[valid]].ravel(), late[center[ids]]]
    cp = float(np.percentile(central, 95))
    fp = float(np.percentile(np.r_[held.ravel(), late], 95))
    info.update(common_center_p95_px=cp, common_field_p95_px=fp)
    if cp < info["chosen_center_p95_px"] and fp <= info["chosen_field_p95_px"]:
        info.update(prediction="common_epoch", fit_center_p95_px=cp,
                    chosen_center_p95_px=cp, chosen_field_p95_px=fp)
        return z, info
    return baseline, info
