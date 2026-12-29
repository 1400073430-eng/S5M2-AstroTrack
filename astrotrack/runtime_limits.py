"""Offline geometric tests on supplied intervals. No device communication."""
import numpy as np

from astrotrack.joint_tracking import (GEOMETRIES, MAX_TRANSLATION_UM, RAD_TO_MDEG,
                                       residual_gains)

NAMES = ("x_um", "y_um", "roll_mdeg")


def demand_at(motion, times, tolerance_um=0.):
    """Absolute X, Y and roll required under both lever spacings.

    Input t uses seconds since shutter opening. The independent channel-error
    cube maps to a componentwise error bound through the same decoder.
    """
    t=np.asarray(times,float)
    if (t.ndim!=1 or not len(t) or not np.isfinite(t).all() or
            t.min()<0 or t.max()>motion.t[-1] or motion.t[0]!=0 or
            not np.isfinite(motion.t).all() or np.any(np.diff(motion.t)<=0) or
            not np.isfinite(motion.channels).all() or
            not np.isfinite(tolerance_um) or tolerance_um<0):
        raise ValueError("invalid trajectory, time or tolerance")
    peaks=[]
    radial=[]
    for span in GEOMETRIES:
        p=motion.pose(span)
        u=np.column_stack([np.interp(t,motion.t,col) for col in p.T])
        axes,radius,_,_=residual_gains(span)
        peaks.append((np.abs(u)+tolerance_um*axes)*[1.,1.,RAD_TO_MDEG])
        radial.append(np.hypot(u[:,0],u[:,1])+tolerance_um*radius)
    return np.maximum(*peaks),np.maximum(*radial)


def check_trace(motion, trace, tolerance_um=0.):
    """Require complete, contiguous validity intervals. No gap filling.

    Each entry gives a bound known to hold throughout [start_s,end_s].
    Adjacent bounds must both hold at their shared boundary. An isolated
    sample without validity times is insufficient. No provenance or safety
    certificate is implied by a passing numerical check.
    """
    if trace is None:
        return dict(status="missing_runtime_limits",hardware_approved=False)
    if not isinstance(trace,list) or not trace:
        raise ValueError("empty runtime trace")
    previous=0.
    times=[]
    bounds=[]
    for entry in trace:
        fields=("start_s","end_s",*NAMES)
        if not isinstance(entry,dict) or any(type(entry.get(k)) not in (int,float)
                or not np.isfinite(entry[k]) for k in fields):
            raise ValueError("interval fields must be finite numbers")
        a,b=entry["start_s"],entry["end_s"]
        cap=[entry[k] for k in NAMES]
        if a!=previous or b<=a or b>motion.t[-1] or min(cap)<0:
            raise ValueError("limit coverage gap, overlap or invalid magnitude")
        # Piecewise linear X/Y/roll: the maximum of each convex absolute
        # value or norm occurs at a knot or at an interval endpoint.
        cut=motion.t[(motion.t>a)&(motion.t<b)]
        times.extend([a,*cut,b])
        bounds.extend([cap]*(len(cut)+2))
        previous=b
    if previous!=motion.t[-1]:
        raise ValueError("incomplete shutter coverage")
    need,radial=demand_at(motion,times,tolerance_um)
    bound=np.asarray(bounds,float)
    failed=np.any(need>bound,axis=1)|(radial>MAX_TRANSLATION_UM)
    i=int(np.argmax(failed))
    return dict(status="rejected" if failed.any() else "within_supplied_limits",
                hardware_approved=False,intervals=len(trace),
                minimum_margin=(bound-need).min(axis=0).tolist(),
                minimum_radial_margin_um=float(MAX_TRANSLATION_UM-radial.max()),
                first_failure_s=float(times[i]) if failed.any() else None,
                axes_at_first_failure=([k for k,flag in zip(NAMES,need[i]>bound[i]) if flag]+
                    (["radial_um"] if radial[i]>MAX_TRANSLATION_UM else [])) if failed.any() else [])


def constant_intervals(motion, caps):
    return [dict(start_s=0.,end_s=float(motion.t[-1]),**dict(zip(NAMES,caps)))]
