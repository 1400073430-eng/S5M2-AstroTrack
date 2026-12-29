"""Pair independent searches and recheck every trajectory against the selected radius."""
import csv
import json
import math
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.m69_focal import (ROOT, OUT, NEW, OLD, BOOT, DRIFT, DEFAULT, LIMITS, TOL,
    GEOMETRIES, cases, compare, require, np, residual_gains)
from astrotrack.joint_tracking import Motion, envelope
from astrotrack.field_profile import PROFILE, W, H, axes


def bounds():
    # Explicitly limited to the focal lengths in this synthetic benchmark.
    axis = [(x,y) for x,y,_ in PROFILE.values()]
    norms = [math.hypot(*pair) for pair in axis]
    allowance = TOL * max(residual_gains(g)[1] for g in GEOMETRIES)
    require(max(norms)+allowance < NEW, "non-binding upper bound failed")
    x, y = 901, 941
    test = axes(100, 22700)[:2]
    needed = math.hypot(W+x,H+y)
    require(test[0] >= x and test[1] >= y and needed <= 22700 and
            NEW < math.hypot(x,y) < OLD, "invalid sensitivity case")
    return dict(foci_tested=len(axis), max_xy_um=[max(t) for t in zip(*axis)],
                max_rectangle_radius_um=max(norms), radial_error_um=allowance,
                rectangle_plus_error_um=max(norms)+allowance,
                boot_plus_error_um=math.hypot(*BOOT[:2])+allowance,
                sensitivity_only=dict(circle_um=22700, focal_mm=100, boot=False, min_xy_um=test,
                    x_um=x, y_um=y, required_circle_um=needed, radius_um=math.hypot(x,y)))


def key(r):
    return r["lens"], r["mm"], r["target"], r["preview_s"]


def index(rows, radius):
    out = {}
    for r in rows:
        k = key(r)
        require(k not in out and r["limit_um"]==radius, k)
        require(r["seconds"]>0 and abs(r["next_s"]-r["seconds"]-.1)<1e-9 and
                r["next_reject"] and r["next_model_px"]>LIMITS[0] and "center" in r["next_reject"], k)
        require(0 <= max(r["center_px"],r["model_px"]) <= LIMITS[0] and
                0 <= r["phase_px"]<=LIMITS[1] and math.isfinite(r["full_px"]), k)
        a = np.array(r["knots"])
        m = Motion(a[:,0],a[:,4:])
        require(m.t[-1]==r["seconds"] and np.allclose(m.knots(),a,rtol=0,atol=1e-8), k)
        lens = dict(focal=k[1], scenario_caps=BOOT)
        e = envelope(lens,m,DEFAULT,10)
        require(e["max_axis_fraction"]<=1 and e["radius_required_um"]<=DEFAULT and
                e["conditional_channel_tolerance_um"]>=TOL-1e-9 and
                abs(e["peak_translation_um"]-r["peak_um"])<1e-8, k)
        info = compare(lens,m)
        require(all(np.allclose(r[n],v,atol=1e-8,rtol=0) for n,v in info.items()), k)
        out[k] = r
    require(set(out)==set(cases()), "incomplete input")
    return out


def paired():
    def load(radius):
        with (OUT/f"trials-{radius}.jsonl").open(encoding="utf8") as f:
            return index((json.loads(line) for line in f), radius)
    old, new = load(OLD), load(NEW)
    rows = []
    for k in sorted(new,key=lambda k:(k[1],k[0],k[2],k[3])):
        a,b = old[k],new[k]
        delta = round(b["seconds"]-a["seconds"],1)
        same = a["knots"]==b["knots"]
        rows.append(dict(lens=k[0], mm=k[1], target=k[2], preview_s=k[3],
             seconds_1500=a["seconds"], seconds_1300=b["seconds"], delta_s=delta,
             identical_knots=same, peak_mm=b["peak_um"]/1000,
             with_error_mm=b["radial_reserved_um"]/1000, used_pct=b["radial_reserved_um"]/NEW*100,
             margin_mm=b["margin_1300_um"]/1000, roll_deg=b["roll_deg"],
             a1_um=b["channels_um"][0],a2_um=b["channels_um"][1],b_um=b["channels_um"][2],
             model_px=b["model_px"],center_px=b["center_px"],full_px=b["full_px"],
             phase_px=b["phase_px"], next_s=b["next_s"],next_model_px=b["next_model_px"],
             next_reject="+".join(b["next_reject"])))
    return rows


def main():
    rows = paired()
    summary = dict(simulated=True, hardware_approved=False, mechanical_clearance_verified=False,
        real_lens_circles_verified=False, runtime_limits_verified=False,
        radius_um=[OLD,NEW], circle_um=DEFAULT,
        boot=BOOT, budgets_px=LIMITS, channel_reserve_um=TOL, drift_diameter_um=DRIFT,
        profile_count=len({(r["lens"],r["mm"]) for r in rows}),
        lenses=len({r["lens"] for r in rows}), focal_mm=sorted({r["mm"] for r in rows}),
        count=len(rows), equal_seconds=sum(r["delta_s"]==0 for r in rows),
        identical_paths=sum(r["identical_knots"] for r in rows),
        next_center_only=sum(r["next_reject"]=="center" for r in rows),
        maxima={n:max(r[n] for r in rows) for n in ("peak_mm","with_error_mm","used_pct","phase_px",
            "model_px","center_px","full_px","roll_deg","seconds_1300")},
        largest_translation=max(rows,key=lambda r:r["with_error_mm"]),
        analysis=bounds())
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf8")
    with (OUT/"comparison.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with (OUT/"focal.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w = csv.writer(f)
        w.writerow(["焦距 mm","镜头","天区","五帧预拍跨度 s","1.5 mm 曝光 s","1.3 mm 曝光 s",
                    "变化 s","峰值合平移 mm","含执行误差合平移 mm","占 1.3 mm 的百分比",
                    "滚转峰值 °","中心模型 px","合成中心拖线 px","全幅拖线 px","下一档中心模型 px"])
        for r in rows:
            w.writerow([r["mm"],r["lens"],r["target"],r["preview_s"],r["seconds_1500"],
                        r["seconds_1300"],r["delta_s"],round(r["peak_mm"],6),
                        round(r["with_error_mm"],6),round(r["used_pct"],3),round(r["roll_deg"],6),
                        *[round(r[k],8) for k in ("model_px","center_px","full_px","next_model_px")]])
    print(json.dumps(summary,allow_nan=False))


if __name__ == "__main__":
    main()
