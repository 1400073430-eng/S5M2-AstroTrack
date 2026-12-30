"""Unverified numerical assumptions for the offline field simulation only.

All distances are effective image-plane micrometres. This is not a table of
physical end stops, a firmware implementation, or a camera control interface.
"""
import math

import numpy as np

W, H = 17820., 11880.
PITCH = W / 3000
REFERENCE = math.hypot(W, H)
DEFAULT = 22500
CHANNELS = np.array([[0., 1., 21200.], [0., 1., -12850.], [1., 0., -400.]])
ALTERNATE_SPAN = 33734.117647058825
# Fixed (X um, Y um, roll millidegrees) input cards from the synthetic
# M2-69 baseline. No interpolation to untested lens settings.
PROFILE = {
    14: (630, 450, 1480),
    16: (630, 450, 1480),
    18: (630, 450, 1480),
    20: (642, 464, 1480),
    22: (655, 478, 1480),
    24: (668, 492, 1480),
    26: (681, 507, 1480),
    28: (694, 521, 1480),
    30: (707, 535, 1480),
    32: (720, 550, 1480),
    34: (732, 564, 1480),
    35: (739, 571, 1480),
    36: (745, 578, 1478),
    40: (765, 607, 1428),
    48: (765, 664, 1329),
    50: (765, 678, 1304),
    52: (765, 692, 1280),
    54: (765, 707, 1255),
    56: (765, 721, 1230),
    58: (765, 735, 1205),
    60: (765, 750, 1180),
    70: (765, 802, 1030),
    80: (765, 802, 880),
    85: (765, 802, 805),
    100: (765, 802, 580),
    105: (765, 802, 580),
    130: (765, 802, 580),
    150: (765, 802, 580),
    160: (765, 802, 580),
    200: (765, 802, 580),
    230: (765, 802, 580),
    300: (765, 802, 580),
}


def axes(focal, radius):
    if radius == DEFAULT and focal in PROFILE:
        return list(PROFILE[focal])
    # Separate static sensitivity test. No supporting physical lens data.
    if (focal, radius) == (100, 22700):
        return [907, 949, 580]
    raise ValueError("unmodelled focal length or image circle")


def demand(tr, angles):
    """Absolute excursions from zero. Radius bounds every linearly interpolated knot interval."""
    xy = np.asarray(tr)*PITCH
    # Rotate the translation into sensor coordinates before taking corner extrema.
    cx,sy = np.cos(angles),np.sin(angles)
    u = xy[:,0]*cx + xy[:,1]*sy
    v = xy[:,1]*cx - xy[:,0]*sy
    radii = np.hypot(W+abs(u),H+abs(v))
    # Chord error <= r * delta_angle^2 / 8, translation is linear.
    required = np.max(np.maximum(radii[:-1],radii[1:])+REFERENCE*np.diff(angles)**2/8)
    peak = [*np.max(abs(xy),axis=0),np.max(abs(np.degrees(angles)))*1000]
    if not np.isfinite([*peak,required]).all():
        raise ValueError("nonfinite motion")
    return [float(a) for a in peak],float(required)
