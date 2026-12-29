"""Shared numerical assumptions, proposal and scoring for synthetic fields."""
import numpy as np
from astrotrack.joint_tracking import (GEOMETRIES, DEFAULT, LIMITS, NUMERICAL_RESERVE,
    design, refine, assess, replay_center, residual_gains)
from astrotrack.runtime_limits import (demand_at, check_trace, constant_intervals)
from scripts.run_pixel_preshot_feedback import project as reference

BOOT = [600., 600., 1000.]  # hypothetical X and Y um, roll millidegrees
# A small inward rounding avoids rejecting a boundary point by two ulps.
L = dict(scenario_caps=[BOOT[0], BOOT[1], BOOT[2]-1e-6])
TOL = min(LIMITS[2]/residual_gains(span)[3] for span in GEOMETRIES)


def guarded_plan(lens,z,feedback,phase_ms,radius,low,extra):
    """Replan with an external bound on the image trajectory diameter.

    Use the balanced start with refined fixed or free pre-roll. The optical
    reserve is constant in pixels, independent of the proposed duration.
    """
    def proposal(tick,quick):
        m=design(lens,z,tick/10,"balanced",GEOMETRIES)
        m=refine(lens,z,m,GEOMETRIES,radius,keep_initial_roll=low)
        s=assess(lens,z,feedback,m,radius,phase_ms,GEOMETRIES,precision=True,
                 residual_um=TOL-1e-9,quick=quick)
        s["strategy"]="low_roll" if low else "adaptive"
        if not quick:
            peak=max(replay_center(lens,z,m,span=p,grid=81,dt=.125,precision=True) for p in GEOMETRIES)
            s["model_px"]=max(s["model_px"],peak+s["validation_px"]+NUMERICAL_RESERVE)
        return s,m
    lo,hi=9,3001
    while hi-lo>1:
        mid=(lo+hi)//2
        s,_=proposal(mid,True)
        if s["rejected"] or s["model_px"]+extra>LIMITS[0]:
            hi=mid
        else:
            lo=mid
    for tick in range(lo,9,-1):
        s,m=proposal(tick,False)
        if not s["rejected"] and s["model_px"]+extra<=LIMITS[0]:
            return s,m
    raise ValueError("no feasible exposure with optical drift reserve")
