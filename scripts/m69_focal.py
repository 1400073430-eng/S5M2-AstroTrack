"""M2-69. Compare the project radial caps on the same simulated low-roll paths."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import json
import math
import os
from pathlib import Path
from unittest.mock import patch
from contextlib import ExitStack
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from scripts.field_common import guarded_plan
from scripts.field_common import (BOOT, L, TOL, DEFAULT, GEOMETRIES, LIMITS, NUMERICAL_RESERVE,
    design, refine, assess, demand_at, check_trace, constant_intervals, reference, replay_center, np)
from scripts.run_center_tracking import example
from astrotrack.joint_tracking import (MAX_TRANSLATION_UM, PROFILES, prepare, PITCH, PIXEL_UM,
    residual_gains, travel_limits)

OUT = ROOT / "results" / "M2-69"
OLD = 1500
NEW = MAX_TRANSLATION_UM
DRIFT = .1
EXTRA = DRIFT / PITCH


def require(ok, reason):
    if not ok:
        raise ValueError(str(reason))


def compare(lens, motion):
    # Each feasible knot lies in both axis rectangles. Between knots the norm
    # is convex. Even adding the entire independent residual budget cannot
    # reach either radius. The remaining optical and servo gates are shared.
    linked = travel_limits(lens, DEFAULT)["linked"]
    require(max(linked[:2]) < NEW < OLD, "radial cap could change an axis")
    radial_error = max(residual_gains(s)[1] for s in GEOMETRIES) * TOL
    upper = math.hypot(*linked[:2]) + radial_error
    require(upper < NEW, "non-binding proof failed; two independent searches needed")
    for axes in (linked, BOOT):
        trial = check_trace(motion, constant_intervals(motion, axes), TOL)
        require(trial["status"] == "within_supplied_limits", trial)
    _, norms = demand_at(motion, motion.t, TOL)
    peak = float(max(norms))
    require(peak <= upper and peak <= NEW and peak <= OLD, peak)
    return dict(linked=linked, upper_um=upper, radial_reserved_um=peak,
                margin_1500_um=OLD-peak, margin_1300_um=NEW-peak)


def one(case, radius=NEW):
    # A historical baseline is confined to this worker's offline test context.
    # The project CLI can only use the current limit. No camera I/O here.
    require(radius in (OLD, NEW), "unknown comparison")
    with ExitStack() as stack:
        if radius == OLD:
            for module in ("joint_tracking", "runtime_limits"):
                stack.enter_context(patch("astrotrack."+module+".MAX_TRANSLATION_UM", OLD))
        return trial(case, radius)


def trial(case, radius):
    model, mm, target, preview = case
    data, _, truth = example(target, lens_key=(model, mm), preview_s=preview,
                              pixel_ratio=PITCH/PIXEL_UM, seed=0)
    lens, z, feedback = prepare(data, precision=True)
    lens["scenario_caps"] = L["scenario_caps"]
    phase = data["phase_ms"]
    plan, path = guarded_plan(lens, z, feedback, phase, DEFAULT, True, EXTRA)

    def at(tick):
        initial = design(lens, z, tick/10, "balanced", GEOMETRIES)
        m = refine(lens, z, initial, GEOMETRIES, DEFAULT, keep_initial_roll=True)
        s = assess(lens, z, feedback, m, DEFAULT, phase, GEOMETRIES,
                   precision=True, residual_um=TOL-1e-9, quick=True)
        if not s["rejected"] and s["model_px"]+EXTRA <= LIMITS[0]:
            s = assess(lens, z, feedback, m, DEFAULT, phase, GEOMETRIES,
                       precision=True, residual_um=TOL-1e-9)
            if not s["rejected"]:
                dense = max(replay_center(lens,z,m,span=g,grid=81,dt=.125,precision=True)
                            for g in GEOMETRIES)
                s["model_px"] = max(s["model_px"], dense+s["validation_px"]+NUMERICAL_RESERVE)
        why = list(s["rejected"])
        if s["model_px"]+EXTRA > LIMITS[0] and "center" not in why:
            why.append("center")
        return s, m, why

    tick = round(plan["seconds"]*10)
    while tick < 3000:
        nxt, proposed, reason = at(tick+1)
        if reason:
            break
        tick, plan, path = tick+1, nxt, proposed
    else:
        raise ValueError("unbracketed")
    require(not plan["rejected"] and plan["model_px"]+EXTRA <= LIMITS[0], case)
    require(plan["translation_limit_um"] == radius, "planner ignored requested test cap")
    both = compare(lens, path)
    # Truth is only used after the model search, never to choose the duration.
    def audit(full):
        return max(replay_center(lens,truth,path,span=g,grid=49,dt=.125,
                   full=full,projector=reference) for g in GEOMETRIES)
    center = audit(False)
    require(center <= LIMITS[0], (case, center))
    return dict(lens=model, mm=int(mm), target=target, preview_s=preview,
                seconds=tick/10, limit_um=radius,
                peak_um=plan["peak_translation_um"], roll_deg=plan["worst_xy_um_roll_mdeg"][2]/1000,
                channels_um=plan["channel_peaks_um"], model_px=plan["model_px"]+EXTRA,
                center_px=center, full_px=audit(True), phase_px=plan["phase_px"],
                next_s=(tick+1)/10, next_reject=reason, next_model_px=nxt["model_px"]+EXTRA,
                knots=path.knots(), **both)


def cases():
    return [(p["model"],p["focal"],target,preview)
            for p in sorted(PROFILES,key=lambda p:("70-300" not in p["model"],p["focal"]))
            for target in ("M31","M42") for preview in (90,180)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,7),default=4)
    parser.add_argument("--baseline",action="store_true",help="independent 1500 um historical control")
    args = parser.parse_args()
    radius = OLD if args.baseline else NEW
    jobs = cases()
    require(NEW == 1300 and DEFAULT == 22500 and len(set(jobs)) == len(jobs), "wrong scenario")
    OUT.mkdir(exist_ok=True,parents=True)
    failed = []
    completed = 0
    with ProcessPoolExecutor(args.workers) as pool, (OUT/f"trials-{radius}.jsonl").open("w",encoding="utf8",newline="\n") as f:
        runs = {pool.submit(one,c,radius):c for c in jobs}
        for future in as_completed(runs):
            try:
                row = future.result()
            except Exception as e:
                print("FAILED",runs[future],repr(e),flush=True)
                failed.append(runs[future])
                continue
            completed += 1
            f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
            f.flush()
            if completed%10 == 0 or completed<=4:
                print(completed,runs[future],row["seconds"],flush=True)
    require(not failed, failed)
    print("complete",completed)


if __name__ == "__main__":
    main()
