"""Synthetic attitude and star measurements for reproducible field tests."""
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from astrotrack.center_tracking import PROFILES, wxyz
from astrotrack.pose_fusion import UP, align
from scripts.run_sensor_preshot_fusion import pole, local_axis, perturb
from scripts.run_pixel_preshot_feedback import render, detect, project

LENSES = [("Lumix S 24/F1.8",24),("Lumix S 50/F1.4",50),
          ("LUMIX S 100mm F2.8 MACRO",100),("LUMIX S 28-200/F4-7.1",200)]
TARGETS = {"M42": -5.391, "M31": 41.26875}
DURATIONS = [5,10,15,20,25,30,40,50,60,80,100,120,180,240,300]


def example(target="M42", lens_index=1, seed=0, pixels=False, *, pixel_ratio=1., lens_key=None,
            preview_s=90, pointing=None):
    rng = np.random.default_rng(5600+seed)
    model,f = LENSES[lens_index] if lens_key is None else lens_key
    lens = next(p for p in PROFILES if (p["model"],p["focal"]) == (model,f))
    lens = dict(lens,pixel_ratio=pixel_ratio)
    if pointing is None:
        dec,roll = TARGETS[target],75.
        lat = 35.
        camera = Rotation.from_rotvec(pole(lat)*.8)*align(local_axis(dec,roll),pole(lat))
    else:
        lat,dec,roll,camera = pointing
        if not np.allclose(camera.apply(local_axis(dec,roll)),pole(lat),atol=1e-10,rtol=0):
            raise ValueError("equatorial and local pointing disagree")
    truth = [dec,roll,math.log(f/50)+.002,1.06]
    mount = Rotation.from_euler("xyz",[90,0,12],degrees=True)
    phone = perturb(rng,camera,.22)*mount.inv()
    up = perturb(rng,Rotation.identity(),.035).apply(camera.inv().apply(UP))
    sid = "synthetic-center-56"
    now = int((11 + preview_s)*1e9)
    common = dict(session_id=sid,calibration_valid=True,sample_ns=now,time_radius_ns=1000000)
    data = dict(session_id=sid,target_ns=now,static_sequence=True,clock_verified=True,
                phase_ms=10,latitude_deg=lat+.0005,latitude_error_deg=.002,rate_bound_deg_s=.1,
                phone=dict(common,frame="phone_to_enu",north_mode="true_native",
                           quaternion_wxyz=wxyz(phone),orientation_uncertainty_deg=.4),
                camera_to_phone=dict(session_id=sid,calibration_valid=True,
                                     quaternion_wxyz=wxyz(mount),bound_deg=.1),
                camera_up=dict(common,frame="camera_optical_up",static_valid=True,
                               vector=up.tolist(),bound_deg=.12),
                lens_verified=True,model=model,focal_mm=f,durations_s=DURATIONS,frames=[])
    stars = rng.uniform([-2600,-1600],[2600,1600],(150,2))
    flux = rng.uniform(3500,8000,len(stars))
    times = [preview_s*i/9 for i in (0,2,4,6,9)]
    for i,pos in enumerate(project(stars,times,lens,truth)):
        if pixels:
            dets = detect(render(pos,flux,seed*100+i,False),1)
        else:
            xy = pos+rng.normal(0,.025,pos.shape)
            dets = np.column_stack((xy,flux))
            dets = dets[np.all(abs(xy)<[3000,2000],axis=1)]
            rng.shuffle(dets)
        data["frames"].append(dict(session_id=sid,sample_ns=int(10e9+times[i]*1e9),
                                   stars=dets.tolist()))
    return data,lens,truth
