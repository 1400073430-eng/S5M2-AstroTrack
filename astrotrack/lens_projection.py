"""Lensfun PTLens motion on the physical grid, with optical-field design probes."""
from functools import lru_cache
import math

import numpy as np

from astrotrack.joint_budget import rotate
from astrotrack.model import OMEGA, PIXEL_UM, basis


def _optics(lens, params):
    dec, roll, logf, strength = map(float, params)
    pitch = PIXEL_UM * float(lens.get("pixel_ratio", 1.))
    focal = 50000 * math.exp(logf)  # micrometres
    a, b, c = (strength * float(x) for x in lens["abc"])
    if min(pitch, focal) <= 0 or not all(map(math.isfinite, (dec, roll, pitch, focal, a, b, c))):
        raise ValueError("invalid lens parameters")
    return dec, math.radians(roll), focal/pitch, 12000/pitch, (a, b, c, 1-a-b-c)


def _gain(r, a, b, c, d):
    return ((a*r + b)*r + c)*r + d


def _slope(r, a, b, c, d):
    return ((4*a*r + 3*b)*r + 2*c)*r + d


@lru_cache(maxsize=128)
def _turns(abc):
    # Stationary points of d(r*g(r))/dr. Check between sample rays too.
    a, b, c, _ = abc
    return tuple(x.real for x in np.roots([12*a, 6*b, 2*c]) if x.imag == 0 and x.real > 0)


def _check_branch(r, abc):
    if not math.isfinite(r) or min(_slope(0., *abc), _slope(r, *abc)) < .5:
        raise ValueError("unsupported radial branch")
    if any(v < r and _slope(v, *abc) < .5 for v in _turns(abc)):
        raise ValueError("unsupported radial branch")


def _inverse_radius(rd, abc):
    r = rd.copy()
    for _ in range(12):
        slope = _slope(r, *abc)
        if np.any(slope < .5):
            raise ValueError("unsupported radial branch")
        delta = (r*_gain(r, *abc) - rd)/slope
        r -= delta
        if np.max(np.abs(delta), initial=0.) < 1e-14:
            break
    if np.any(r < 0) or np.max(np.abs(r*_gain(r, *abc) - rd), initial=0.) > 1e-12:
        raise ValueError("radial inversion did not converge")
    _check_branch(float(r.max(initial=0.)), abc)
    return r


def project(points, t, lens, params):
    """Propagate distorted optical coordinates [px] to each time [s], returning T×N×2.

    A fixed camera sees an exact sidereal rotation. Compose that rotation in
    the rolled camera frame before projecting. Lensfun gain is applied once
    in each direction, in units of the reference half-height (12 mm).
    """
    p, t = np.asarray(points, float), np.asarray(t, float)
    if (p.ndim != 2 or p.shape[1] != 2 or t.ndim != 1 or
            not np.isfinite(p).all() or not np.isfinite(t).all()):
        raise ValueError("expected finite Nx2 points and a vector of times")
    dec, roll, focal, unit, abc = _optics(lens, params)
    rd = np.sqrt(p[:, 0]**2 + p[:, 1]**2)/unit
    ru = _inverse_radius(rd, abc)
    rays = np.empty((3, len(p)))
    rays[:2] = p.T / (focal*_gain(ru, *abc))
    rays[2] = 1.
    cr, sr = math.cos(roll), math.sin(roll)
    B = basis(dec) @ np.array([[cr, sr, 0.], [-sr, cr, 0.], [0., 0., 1.]])
    theta = -OMEGA*t
    spin = np.zeros((len(t), 3, 3))
    spin[:, 0, 0] = spin[:, 1, 1] = np.cos(theta)
    spin[:, 1, 0] = np.sin(theta)
    spin[:, 0, 1] = -spin[:, 1, 0]
    spin[:, 2, 2] = 1.
    v = (B.T @ spin @ B) @ rays
    if np.any(v[:, 2] <= 0):
        raise ValueError("invalid projected ray")
    xy = v[:, :2]
    xy /= v[:, 2:3]
    r = np.sqrt(xy[:, 0]**2 + xy[:, 1]**2)*(focal/unit)
    _check_branch(float(r.max(initial=0.)), abc)
    xy *= (focal*_gain(r, *abc))[:, None, :]
    return xy.transpose(0, 2, 1)


@lru_cache(maxsize=128)
def _rings(abc, unit_over_focal):
    # For radial gain g, the Jacobian acts by g tangentially and g+r*g'
    # radially. Gnomonic sky motion adds a radial factor 1+(rho/f)^2.
    from numpy.polynomial import Polynomial
    g = Polynomial(abc[::-1])
    radial = (g + Polynomial([0., 1.])*g.deriv()) * Polynomial([1., 0., unit_over_focal**2])
    return tuple(x.real for q in (g, radial) for x in q.deriv().roots()
                 if abs(x.imag) < 1e-10 and x.real > 0)


def distortion_probes(lens, params, seconds, initial_poses, pitch_um, half_size):
    """Sample local optical velocity extrema and map mid-exposure rays back to the ROI.

    These extra design points supplement the regular grid. Only a separate
    trajectory replay can accept a design. Poses use µm, µm, radians.
    """
    _, roll, focal, unit, abc = _optics(lens, params)
    half = np.asarray(half_size, float)
    poses = np.asarray(initial_poses, float)
    if (poses.ndim != 2 or poses.shape[1] != 3 or len(poses) == 0 or
            not np.isfinite(poses).all() or half.shape != (2,) or
            not np.isfinite(half).all() or min(half) <= 0 or
            not math.isfinite(seconds) or not math.isclose(unit*pitch_um, 12000., rel_tol=1e-9)):
        raise ValueError("invalid probe geometry or pixel pitch")
    drift = np.array([math.cos(roll), math.sin(roll)])
    cross = np.array([-drift[1], drift[0]])
    directions = np.stack((drift, -drift, cross, -cross))
    # The accepted radial slope is at least 1/2. An undistorted radius
    # therefore cannot exceed twice the corresponding observed radius.
    initial = np.linalg.norm(half) + np.max(np.linalg.norm(poses[:, :2], axis=1))/pitch_um
    max_angle = math.atan2(2*initial, focal) + abs(OMEGA*seconds)/2
    samples = []
    for root in _rings(abc, unit/focal):
        if math.atan2(root*unit, focal) > max_angle:
            continue
        try:
            _check_branch(root, abc)
        except ValueError:
            continue
        radius = unit * root * _gain(root, *abc)
        samples.extend(radius*directions)
        for i, edge in enumerate(half):
            if radius >= edge:
                other = math.sqrt(radius**2 - edge**2)
                for x in (edge, -edge):
                    for y in (other, -other):
                        samples.append((x, y) if i == 0 else (y, x))
    if not samples:
        return np.empty((0, 2))
    first = project(samples, [-.5*seconds], lens, params)[0]
    probes = np.vstack([rotate(first-p[:2]/pitch_um, -p[2]) for p in poses])
    return np.clip(probes, -half, half)
