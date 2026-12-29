"""Offline field-dependent residuals. Motion is an estimated sensor pose, not a command."""
import math
import numpy as np
from scipy.ndimage import map_coordinates
from astrotrack.joint_budget import rotate
from astrotrack.joint_tracking import NOMINAL_SPAN, PITCH, grid_at_start
from astrotrack.lens_projection import project
from astrotrack.rigid_limit import sensor_coordinates, roi_grid


def interpolate(motion, times, span=NOMINAL_SPAN):
    t = np.asarray(times, float)
    if (t.ndim != 1 or len(t)==0 or not np.isfinite(t).all() or
            not np.isfinite(motion.t).all() or motion.t[0]!=0 or
            np.any(np.diff(motion.t)<=0) or t.min()<0 or t.max()>motion.t[-1] or
            not np.isfinite(motion.channels).all()):
        raise ValueError("out of range or invalid times/pose")
    return np.column_stack([np.interp(t, motion.t, v) for v in motion.pose(span).T])


def tracks(ref, times, lens, params, motion, *, span=NOMINAL_SPAN, projector=project):
    """From opening sensor coordinates to instantaneous positions on the active area."""
    p0 = motion.pose(span)[0]
    p = interpolate(motion, times, span)
    optical = projector(grid_at_start(np.asarray(ref),p0), times, lens, params)
    return sensor_coordinates(optical, p[:,:2]/PITCH, p[:,2])


def register_points(points, time, lens, params, motion, *, span=NOMINAL_SPAN):
    """Inverse projected coordinates for the middle of one subexposure."""
    p0, pm = interpolate(motion,[0.,time],span)
    xy = np.asarray(points,float)
    if xy.ndim < 2 or xy.shape[-1]!=2:
        raise ValueError("expected (...,2) points")
    optical = grid_at_start(xy.reshape(-1,2),pm)
    start = project(optical,[-time],lens,params)[0]
    return rotate(start-p0[:2]/PITCH,-p0[2]).reshape(xy.shape)


def stack_region(frames, centers, midpoints, output_xy, lens, params, motion, *, order=3):
    """Rectify equal-duration, calibrated monochrome frames onto one reference patch.

    Coordinates in full-resolution centered sensor pixels. centers is the (x,y)
    location of each input patch's top-left pixel. No extrapolation or filling
    missing data. Use only for simulations or already calibrated frames.
    """
    ref = np.asarray(output_xy,float)
    if (ref.ndim!=3 or ref.shape[-1]!=2 or len(frames)==0 or
            len(frames)!=len(centers) or len(frames)!=len(midpoints) or
            np.any(np.diff(midpoints)<=0) or order not in (1,3)):
        raise ValueError("invalid patch or exposure list")
    total = np.zeros(ref.shape[:2])
    for image, origin, t in zip(frames,centers,midpoints):
        image = np.asarray(image,float)
        if (image.ndim!=2 or not np.isfinite(image).all() or np.shape(origin)!=(2,) or
                not np.isfinite(origin).all()):
            raise ValueError("bad calibrated input")
        # Sample directly at the forward mapping. Do not undistort and warp twice.
        q = tracks(ref.reshape(-1,2),[t],lens,params,motion)[0]-origin
        if np.any(q < order) or np.any(q > np.array(image.shape[::-1])-1-order):
            raise ValueError("no common interpolation support")
        total += map_coordinates(image, q.T[::-1],order=order,mode="constant",
                                 cval=np.nan).reshape(total.shape)
    return total/len(frames)


def count_for_field(lens, params, motion, target_px=.38):
    """A scheduling heuristic, not a guaranteed blur bound. No truth parameters."""
    if not np.isfinite(target_px) or target_px<=0:
        raise ValueError("invalid geometric objective")
    t = motion.t
    ref = roi_grid(lens["focal"],.99,25)
    path = tracks(ref,t,lens,params,motion)
    # Sum segment lengths per star, including curvature. Verify on other samples later.
    distance = np.linalg.norm(np.diff(path,axis=0),axis=-1).sum(axis=0)
    return max(1,math.ceil(float(distance.max())/target_px))


def motion_transfer(shape, offsets):
    """Local transfer for uniformly timed displacement samples in pixels (x,y)."""
    h,w = shape
    xy = np.asarray(offsets,float)
    if xy.ndim!=2 or xy.shape[1]!=2 or not len(xy) or not np.isfinite(xy).all():
        raise ValueError("invalid point spread trajectory")
    u = np.exp(-2j*np.pi*xy[:,0,None]*np.fft.fftfreq(w))
    v = np.exp(-2j*np.pi*xy[:,1,None]*np.fft.fftfreq(h))
    return v.T @ u / len(xy)


def restore_patch(image, offsets, penalty=.06):
    """Regularized local nonblind restoration. Do not sharpen unaffected central patches.

    Odd-sized context avoids an unmatched Nyquist bin. Reflect-pad an already
    isolated patch. Only the valid interior should be used in comparisons.
    """
    image = np.asarray(image,float)
    if (image.ndim!=2 or min(image.shape)<15 or any(k%2==0 for k in image.shape) or
            not np.isfinite(image).all() or not np.isfinite(penalty) or penalty<=0):
        raise ValueError("invalid patch or regularization")
    shifts = np.asarray(offsets,float)
    if shifts.ndim!=2 or shifts.shape[1]!=2 or not len(shifts) or not np.isfinite(shifts).all():
        raise ValueError("invalid displacement")
    if np.linalg.norm(shifts,axis=1).max() >= min(image.shape)/4:
        raise ValueError("kernel too large for patch")
    pad = max(8,int(np.ceil(np.abs(shifts).max()))+6)
    block = np.pad(image,pad,mode="reflect")
    otf = motion_transfer(block.shape,shifts)
    y,x = (np.sin(np.pi*np.fft.fftfreq(n))**2 for n in block.shape)
    correction = np.conj(otf)/(np.abs(otf)**2+penalty*(y[:,None]+x))
    restored = np.fft.ifft2(np.fft.fft2(block)*correction).real
    return restored[pad:-pad,pad:-pad]


def lucy_patch(image, offsets, sky, iterations=5):
    """Early stopped Richardson-Lucy with a known constant sky and a motion-only PSF.

    'image' is sky-subtracted in the same units as 'sky'. Only retain the valid
    interior. Read noise is not Poisson, so this is a comparison, not an MLE.
    """
    image, xy = np.asarray(image,float), np.asarray(offsets,float)
    if (image.ndim!=2 or min(image.shape)<15 or not np.isfinite(image).all() or
            xy.ndim!=2 or xy.shape[1]!=2 or not len(xy) or not np.isfinite(xy).all() or
            np.max(np.abs(xy))>=min(image.shape)/4 or
            not np.isfinite(sky) or sky<0 or type(iterations)!=int or not 1<=iterations<=50):
        raise ValueError("invalid Richardson-Lucy input")
    radius=int(np.ceil(abs(xy).max()))+1
    padding=max(8,radius*2)
    data=np.pad(np.maximum(image+sky,0.),padding,mode="reflect")
    # Positive PSF via a bilinear splat. Offsets are in x,y order.
    kernel=np.zeros_like(data)
    lower=np.floor(xy).astype(int)
    fraction=xy-lower
    for dx,dy in ((0,0),(0,1),(1,0),(1,1)):
        weights=np.prod(1-np.abs(fraction-[dx,dy]),axis=1)/len(xy)
        np.add.at(kernel,(lower[:,1]+dy,lower[:,0]+dx),weights)
    transfer=np.fft.rfft2(kernel)
    def apply(values,filt):
        return np.fft.irfft2(np.fft.rfft2(values)*filt,s=data.shape,axes=(0,1))
    tiny=max(np.max(data)*1e-12,1e-16)
    estimate=np.maximum(data-sky,tiny)
    for _ in range(iterations):
        ratio=data/np.maximum(apply(estimate,transfer)+sky,tiny)
        estimate*=np.maximum(apply(ratio,transfer.conj()),0.)
    return estimate[padding:-padding,padding:-padding]
