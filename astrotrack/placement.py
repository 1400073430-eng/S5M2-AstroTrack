"""Center-first optimization of the starting pose and relative endpoint."""
import math

import numpy as np
from scipy.optimize import minimize

from astrotrack.field_profile import CHANNELS, PITCH
from astrotrack.center_tracking import CENTER
from astrotrack.joint_budget import rotate, support
from astrotrack.lens_projection import distortion_probes, project
from astrotrack.rigid_limit import roi_grid


def trail_upper(history):
    """Bound each sampled diameter by its chord-aligned bounding rectangle."""
    d = history[-1] - history[0]
    length = np.hypot(d[:, 0], d[:, 1])
    unit = d / np.where(length > 0, length, 1.)[:, None]
    unit[length == 0] = (1., 0.)
    x, y = history[:, :, 0], history[:, :, 1]
    u, v = unit.T
    along = np.ptp(x*u + y*v, axis=0)
    across = np.ptp(y*u - x*v, axis=0)
    upper = np.hypot(along, across)
    # Both are conservative. When switching on the directional calculation,
    # keep the bound monotone as additional time samples enter a fixed chord.
    curved = across > .02 * length
    if curved.any():
        switch = np.hypot(along[curved], .02 * length[curved])
        upper[curved] = np.minimum(upper[curved], np.maximum(switch, support(history[:, curved])[1]))
    return np.maximum(length, upper)


def refine(lens, z, motion, spans, radius, *, keep_initial_roll=False):
    """Local minimax proposal. Acceptance always uses travel checks and dense replay.

    Six parameters move the initial sensor placement and endpoint difference.
    Linearize the optical residual. All trial points share the same actuator
    channels under both arm-spacing hypotheses.
    """
    from astrotrack.joint_tracking import (Motion, RAD_TO_MDEG, SCALE, LIMITS, residual_gains,
        axis_crossings, decode, fit_center, grid_at_start, travel_limits)

    limits = np.array(list(travel_limits(lens, radius).values()), float)
    limits[:, 2] /= RAD_TO_MDEG
    if np.any(limits <= 0):
        return motion
    t = motion.t
    duration = float(t[-1])
    grid = roi_grid(lens["focal"], .5, 25)
    poses = motion.pose()[[0, -1]]
    # Physical units per dimensionless unit of the local search.
    common = np.minimum(limits.min(axis=0), [120., 120., math.radians(1.5)])
    shifts = np.zeros((6, 2, 3))
    if keep_initial_roll:
        common[2] = 0.  # Keep the balanced pre-roll. Relative roll remains free.
    shifts[:3] = np.diag(common)[:, None, :]
    shifts[3:, 1] = np.diag([PITCH, PITCH, 1/SCALE]) * .12

    def field(first):
        initial = [decode((first @ CHANNELS.T)[None], s)[0] for s in spans]
        probes = distortion_probes(lens, z, duration, initial, PITCH, CENTER)
        refs = np.vstack([grid, probes] + [axis_crossings(lens,z,duration,p) for p in initial])
        return refs, initial

    def residual(points, pair):
        err = []
        for span in spans:
            start, end = decode(pair @ CHANNELS.T, span)
            rays = project(grid_at_start(points, start), [duration], lens, z)[0]
            err.append(rotate(rays - end[:2]/PITCH, -end[2]) - points)
        return np.vstack(err)

    # Reserve only the displacement error corresponding to the existing
    # execution budget. Radial, corner and channel constraints are replayed
    # on the complete path before acceptance, for both arm spacings.
    tolerance = min(LIMITS[2]/residual_gains(s)[3] for s in spans)
    ranges = [limits.min(axis=0) - tolerance*residual_gains(s)[0] for s in spans]
    if np.min(ranges) <= 0:
        return motion

    def travel(pair):
        ratios = np.concatenate([decode(pair @ CHANNELS.T, s)/cap
                                 for s,cap in zip(spans,ranges)])
        return np.r_[ratios.ravel(), -ratios.ravel()]

    matrix = np.stack([travel(step) for step in shifts], axis=1)
    if max(travel(poses)) >= 1.:
        return motion
    for iteration in range(3):
        ref, _ = field(poses[0])
        norm = np.linalg.norm(residual(ref, poses), axis=1)
        pick = np.argpartition(norm, -32)[-32:]
        points = ref[np.unique(pick % len(ref))]
        base = residual(points, poses)
        h = .0002
        deriv = np.stack([(residual(points, poses + h*step) - base)/h
                          for step in shifts], axis=2)
        room = 1. - travel(poses)

        def constraints(x):
            delta = base + deriv @ x[:6]
            return np.r_[x[6] - np.linalg.norm(delta, axis=1), room - matrix @ x[:6]]

        def jac(x):
            delta = base + deriv @ x[:6]
            delta /= np.maximum(np.linalg.norm(delta, axis=1, keepdims=True), 1e-12)
            grad = -np.einsum("ni,nij->nj", delta, deriv)
            return np.vstack((np.column_stack((grad, np.ones(len(grad)))),
                              np.column_stack((-matrix, np.zeros(len(room))))))

        seed = np.r_[np.zeros(6), max(norm)]
        trust = .5**iteration
        step = minimize(lambda x: x[6], seed, jac=lambda _: np.eye(7)[6], method="SLSQP",
                        bounds=[(-trust,trust)]*6 + [(0.,None)],
                        constraints=dict(type="ineq",fun=constraints,jac=jac),
                        options=dict(ftol=1e-9, maxiter=45))
        if not step.success or not np.isfinite(step.x).all():
            break
        update = np.tensordot(step.x[:6], shifts, axes=1)
        # Reproject all points after every change to the initial pose.
        for factor in (1., .5, .25, .125):
            trial = poses + factor*update
            error = np.linalg.norm(residual(ref, trial), axis=1).max()
            if error < max(norm) - 1e-8:
                poses = trial
                break
        else:
            break
        if max(abs(step.x[:3])) < .001:
            break
    first = poses[0]
    ref, initial = field(first)
    targets = [project(grid_at_start(ref,p), [duration/2, duration], lens, z) for p in initial]
    mid, end = (fit_center(ref, q, spans) for q in zip(*targets))
    u = (t/duration)[:, None]
    path = first + u*(end-first) + 4*u*(1-u)*(mid-(first+end)/2)
    return Motion(t, path @ CHANNELS.T)
