"""Same total open time as M2-69. Independent projection audit, not camera I/O."""
import os
import sys
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import csv
import math

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"

import numpy as np
from astrotrack.field_stabilization import count_for_field, tracks, register_points
from astrotrack.joint_tracking import (Motion, GEOMETRIES, PITCH, PIXEL_UM, prepare,
                                     MAX_TRANSLATION_UM, DEFAULT, LIMITS)
from astrotrack.rigid_limit import roi_grid
from astrotrack.joint_budget import support
from scripts.run_center_tracking import example
from scripts.run_pixel_preshot_feedback import project as reference
from scripts.m69_focal import compare, DRIFT, cases

OUT = ROOT/"results/M2-70"
ARCHIVE = ROOT/"results/M2-69/trials-1300.jsonl"
TARGET = .38


def key(r):
    return r["lens"],r["mm"],r["target"],r["preview_s"]


def load():
    rows=[json.loads(s) for s in ARCHIVE.read_text(encoding="utf8").splitlines()]
    if len(rows)!=len(cases()) or {key(r) for r in rows}!=set(cases()):
        raise ValueError("incomplete M2-69 data")
    return rows


def scenario(row):
    name,mm,target,pre = key(row)
    data,_,truth=example(target,lens_key=(name,mm),preview_s=pre,
                         pixel_ratio=PITCH/PIXEL_UM,seed=0)
    lens,z,feedback=prepare(data,precision=True)
    a=np.asarray(row["knots"])
    m=Motion(a[:,0],a[:,4:])
    if (row["limit_um"]!=MAX_TRANSLATION_UM or m.t[-1]!=row["seconds"] or
            row["model_px"]>LIMITS[0] or row["center_px"]>LIMITS[0] or
            abs(compare(lens,m)["radial_reserved_um"]-row["radial_reserved_um"])>1e-7):
        raise ValueError("unverified source exposure")
    lens["field_reserve_px"]=feedback["chosen_field_p95_px"]*m.t[-1]/feedback["validation_span_s"]
    return lens,z,truth,m


def partition(m,n,dt=.125):
    if not isinstance(n,int) or n<1 or dt<=0 or not np.isfinite(dt):
        raise ValueError("invalid burst")
    edges = np.linspace(0,m.t[-1],n+1)
    centers = (edges[1:]+edges[:-1])/2
    times = [np.union1d(np.linspace(a,b,math.ceil((b-a)/dt)+1),m.t[(m.t>a)&(m.t<b)])
             for a,b in zip(edges,edges[1:])]
    return centers,times


def schedule(lens,z,m):
    # Check predicted residuals under BOTH lever hypotheses. The registrar
    # knows only the nominal geometry. No simulated truth is passed here.
    ref=roi_grid(lens["focal"],.99,17)
    reserve=lens["field_reserve_px"]+DRIFT/PITCH
    if not np.isfinite(reserve) or reserve>=LIMITS[0]:
        raise ValueError("insufficient edge budget")
    start=count_for_field(lens,z,m,TARGET)
    for n in range(start,41):
        mids,parts=partition(m,n,dt=1.)
        t=np.concatenate(parts)
        worst=0.
        for span in GEOMETRIES:
            y=tracks(ref,t,lens,z,m,span=span)
            aligned=[]
            for mid,points in zip(mids,np.split(y,np.cumsum(list(map(len,parts)))[:-1])):
                aligned.append(register_points(points,mid,lens,z,m))
            worst=max(worst,float(max(support(np.concatenate(aligned)-ref)[1])))
        if worst+reserve<=LIMITS[0]:
            return n, worst+reserve
    raise ValueError("no split passed the planning screen")


def run(row,guard=False):
    lens,z,truth,m=scenario(row)
    return audit(row,lens,z,truth,m,guard)


def audit(row,lens,z,truth,m,guard=True):
    # Select number of frames from predicted residuals, not simulated truth.
    n,predicted=schedule(lens,z,m) if guard else (count_for_field(lens,z,m,TARGET),None)
    mids,parts=partition(m,n)
    t=np.concatenate(parts)
    center=roi_grid(row["mm"],.5,21)
    wide=roi_grid(row["mm"],.99,33)
    edge=wide[np.max(abs(wide)/[3000,2000],axis=1)>.5]
    q=np.vstack((center,edge))
    values=[]
    for span in GEOMETRIES:
        y=tracks(q,t,lens,truth,m,span=span,projector=reference)
        if np.any(abs(y)>[2999.5,1999.5]):
            raise ValueError("ray outside sensor")
        aligned=np.empty_like(y)
        i=0
        for mid,times in zip(mids,parts):
            block=slice(i,i+len(times))
            aligned[block]=register_points(y[block],mid,lens,z,m)
            i+=len(times)
        def check(p):
            diam=support(p-q)[1]
            return float(max(diam[:len(center)])),float(max(diam[len(center):]))
        values.append([*check(y),*check(aligned)])
    before_c,before_e,after_c,after_e=map(float,np.max(values,axis=0))
    return dict(lens=row["lens"],mm=row["mm"],target=row["target"],preview_s=row["preview_s"],
        total_s=row["seconds"],frames=n,sub_s=row["seconds"]/n,predicted_with_reserve_px=predicted,
        center_before_px=before_c,edge_before_px=before_e,
        center_after_px=after_c,edge_after_px=after_e,
        reduction_pct=100*(1-after_e/before_e),
        center_plus_drift_px=after_c+DRIFT/PITCH,edge_plus_drift_px=after_e+DRIFT/PITCH,
        center_preserved=after_c<=before_c, geometric_pass=max(after_c,after_e)+DRIFT/PITCH<=.5)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,7),default=4)
    parser.add_argument("--guard",action="store_true")
    args=parser.parse_args()
    rows=load()
    OUT.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(args.workers) as pool:
        results=[]
        for i,r in enumerate(pool.map(run,rows,[args.guard]*len(rows)),1):
            results.append(r)
            if i%25==0:
                print(i,r["mm"],r["frames"],r["edge_after_px"],flush=True)
    results.sort(key=key)
    label="guarded" if args.guard else "segments"
    with (OUT/(label+".csv")).open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)
    stats=dict(synthetic=True,hardware_approved=False,continuous_sensor_path=True,guard=args.guard,
               readout_gaps_s=0,raw_capture_verified=False,simulated_star_coordinates_only=True,
               center_grid=21,field_grid=33,field_fraction=.99,target_px=TARGET,
               uniform_drift_diameter_um=DRIFT,image_circle_um=DEFAULT,project_radius_um=MAX_TRANSLATION_UM,
               cases=len(results),center_preserved=sum(r["center_preserved"] for r in results),
               passed=sum(r["geometric_pass"] for r in results),
               ranges={k:dict(zip(("min","median","max"),map(float,np.percentile(
                       [r[k] for r in results],[0,50,100]))))
                       for k in ("frames","sub_s","edge_before_px","edge_after_px","center_before_px",
                                 "center_after_px","reduction_pct","edge_plus_drift_px")})
    (OUT/(label+".json")).write_text(json.dumps(stats,allow_nan=False,indent=2),encoding="utf8")
    print(stats)


if __name__=="__main__":
    main()
