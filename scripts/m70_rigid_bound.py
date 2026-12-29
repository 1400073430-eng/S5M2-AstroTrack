"""M2-70: geometric floor on single-frame, planar rigid compensation.

The same sky rays, optics, initial field and duration must be kept. If endpoints
of an edge ray i and a central ray j move by e_i and c_j, respectively,
the reverse triangle inequality gives |d_ij(T) - d_ij(0)| <= e_i + c_j.
Planar translation/roll cannot change either distance. Thus e_max is at
least the maximum edge/center distance change minus the center budget.
A pair of edge rays alone gives half their absolute change. These bounds are
for sampled star positions, not PSF widths or a bound on an altered field.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.spatial.distance import cdist
from astrotrack.joint_tracking import GEOMETRIES, LIMITS, MAX_TRANSLATION_UM, Motion, PITCH, PIXEL_UM, grid_at_start
from astrotrack.rigid_limit import roi_grid, sensor_coordinates
from scripts.m69_focal import cases
from scripts.run_center_tracking import example
from scripts.run_pixel_preshot_feedback import project as reference

SOURCE = ROOT / "results/M2-69/trials-1300.jsonl"
OUT = ROOT / "results/M2-70"
STEP = .125
SIDE = 25
FRACTION = .99
SENSOR = np.array([3000., 2000.])
CENTER_CAP = LIMITS[0]
EPS = 1e-6


def require(test, label):
    if not test:
        raise ValueError(label)


def pair_bound(start, end, n):
    """Distances use the optical plane before applying the actuator trajectory."""
    change_ec = abs(cdist(end[n:], end[:n]) - cdist(start[n:], start[:n]))
    change_ee = abs(cdist(end[n:], end[n:]) - cdist(start[n:], start[n:]))
    i, j = np.unravel_index(change_ec.argmax(), change_ec.shape)
    u, v = np.unravel_index(change_ee.argmax(), change_ee.shape)
    cross = float(change_ec[i,j]) - CENTER_CAP
    edge = float(change_ee[u,v])/2
    if cross >= edge:
        return max(0.,cross), edge, cross, (n+i, j), "edge_center"
    return edge, edge, cross, (n+u, n+v), "edge_edge"


def inspect_pose(motion, span, lens, truth, stars, n, times):
    pose = motion.pose(span)
    rays = grid_at_start(stars, pose[0])
    raw = reference(rays, times, lens, truth)
    xy = np.column_stack([np.interp(times,motion.t,col) for col in pose[:,:2].T])/PITCH
    roll = np.interp(times,motion.t,pose[:,2])
    observed = sensor_coordinates(raw, xy, roll)
    require(np.max(abs(observed[0]-stars)) < EPS, "initial optical round trip")
    # A discarded ray cannot serve as a witness. Check the entire sampled path.
    margin = SENSOR - np.max(abs(observed), axis=(0,1))
    require(min(margin) > 0., "one or more sample rays leave the frame")
    lower, ee, ec, (i,j), kind = pair_bound(raw[0],raw[-1],n)
    endpoint = np.linalg.norm(observed[-1]-observed[0],axis=1)
    center = float(max(endpoint[:n]))
    edge = float(max(endpoint[n:]))
    require(center <= CENTER_CAP and lower <= edge+EPS, "endpoint check failed")
    # Verify the witness in moving sensor coordinates, independently of cdist.
    d0,d1 = [float(np.linalg.norm(frame[i]-frame[j])) for frame in (observed[0],observed[-1])]
    change = abs(d1-d0)
    require(change <= endpoint[i]+endpoint[j]+EPS, "reverse triangle check")
    measured_lower = change-CENTER_CAP if kind=="edge_center" else change/2
    require(abs(measured_lower-lower)<EPS, "distances changed under rigid motion")
    data = dict(span_um=span, lower_px=lower, edge_center_lower_px=ec, edge_edge_lower_px=ee,
                edge_endpoint_px=edge, center_endpoint_px=center, visible_margin_px=float(min(margin)))
    witness = dict(pair=kind, start_xy_px=observed[0,[i,j]].tolist(),
                   end_xy_px=observed[-1,[i,j]].tolist(), distances_px=[d0,d1],
                   change_px=change, endpoint_shifts_px=endpoint[[i,j]].tolist(),
                   margin_xy_px=margin.tolist())
    return data, witness


def audit(r):
    require(r["limit_um"] == MAX_TRANSLATION_UM == 1300 and r["model_px"] <= CENTER_CAP and
            r["center_px"] <= CENTER_CAP, "unexpected M2-69 candidate")
    m = np.asarray(r["knots"],float)
    require(m.ndim==2 and m.shape[1]==7 and np.all(np.isfinite(m)) and m[0,0]==0 and
            m[-1,0]==r["seconds"] and np.all(np.diff(m[:,0])>0), "invalid path")
    motion = Motion(m[:,0],m[:,4:])
    require(np.allclose(motion.knots(),m,rtol=0.,atol=1e-8), "M2-69 pose mismatch")
    _,lens,truth = example(r["target"], lens_key=(r["lens"],r["mm"]),
                           preview_s=r["preview_s"],seed=0,pixel_ratio=PITCH/PIXEL_UM)
    center = roi_grid(r["mm"], .5, SIDE)
    outer = roi_grid(r["mm"], FRACTION, SIDE).reshape(SIDE,SIDE,2)
    edge = np.vstack([outer[0],outer[-1],outer[1:-1,0],outer[1:-1,-1]])
    require(len(edge)==4*(SIDE-1), "edge ring")
    stars = np.vstack((center,edge))
    times = np.union1d(motion.t,np.linspace(0,r["seconds"],math.ceil(r["seconds"]/STEP)+1))
    require(max(np.diff(times))<=STEP+1e-12, "time step")
    by_span = {}
    details = {}
    for name,s in zip(("nominal","alternate"),GEOMETRIES,strict=True):
        data,witness = inspect_pose(motion,s,lens,truth,stars,len(center),times)
        by_span[name] = data
        details[name] = witness
    out = {k:r[k] for k in ("lens","mm","target","preview_s","seconds")}
    out.update(lower_px=min(d["lower_px"] for d in by_span.values()),
               edge_endpoint_px=max(d["edge_endpoint_px"] for d in by_span.values()),
               center_endpoint_px=max(d["center_endpoint_px"] for d in by_span.values()),
               visible_margin_px=min(d["visible_margin_px"] for d in by_span.values()),
               times_per_span=len(times))
    for name,data in by_span.items():
        out.update({name+"_"+k:v for k,v in data.items()})
    return out, details


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers",type=int,choices=range(1,5),default=2)
    args = cli.parse_args()
    raw = SOURCE.read_bytes()
    jobs = [json.loads(line) for line in raw.splitlines()]
    jobs.sort(key=lambda r:(r["mm"],r["lens"],r["target"],r["preview_s"]))
    keys = [(r["lens"],r["mm"],r["target"],r["preview_s"]) for r in jobs]
    require(len(keys)==len(set(keys))==264 and set(keys)==set(cases()), "incomplete source")
    require(CENTER_CAP==.5 and len(GEOMETRIES)==2, "settings")
    if args.workers==1:
        results = list(map(audit,jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            results = list(pool.map(audit,jobs))
    rows = [r for r,_ in results]
    floors = np.asarray([r["lower_px"] for r in rows])
    summary = dict(count=len(rows), spans_per_case=2,
                   min_lower_px=float(min(floors)), median_lower_px=float(np.median(floors)),
                   max_lower_px=float(max(floors)),
                   over_0_5_px=int(sum(floors>.5)), over_1_px=int(sum(floors>1)),
                   over_2_px=int(sum(floors>2)),
                   max_center_endpoint_px=max(r["center_endpoint_px"] for r in rows),
                   min_sampled_visible_margin_px=min(r["visible_margin_px"] for r in rows),
                   total_pose_samples=2*sum(r["times_per_span"] for r in rows))
    doc = dict(simulated=True, hardware_approved=False, source=SOURCE.relative_to(ROOT).as_posix(),
               source_sha256=hashlib.sha256(raw).hexdigest(), summary=summary,
               scope="Fixed initial star set and duration. X/Y/roll only. Synthetic projections, no pixel PSF.",
               center_limit_px=CENTER_CAP, center_grid=[SIDE,SIDE], center_dimensions_px=[3000,2000],
               perimeter_fraction=FRACTION, edge_samples=4*(SIDE-1), sampling_step_max_s=STEP,
               visibility="All 721 initial rays checked at all command knots and time samples. No continuous visibility claim.",
               inequality="abs(d(T)-d(0)) <= endpoint_shift(i)+endpoint_shift(j).",
               bound="max(max_edge_center_abs_change - center_limit, max_edge_edge_abs_change / 2)",
               reduction="lower_px is the smaller bound over two spans. Endpoint shifts are the larger observed value. Per-span witnesses are separate.",
               rows=[dict(row,witness=w) for row,w in results])
    payload = json.dumps(doc,ensure_ascii=False,allow_nan=False,indent=2)
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/"rigid.json").write_text(payload+"\n",encoding="utf8")
    with (OUT/"rigid.csv").open("w",encoding="utf-8-sig",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps(summary,allow_nan=False))


if __name__ == "__main__":
    main()
