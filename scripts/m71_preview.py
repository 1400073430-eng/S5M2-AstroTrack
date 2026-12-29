"""Matched-noise preshot comparisons. Synthetic data only, no hardware commands."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os, sys, csv, json, argparse, math
from collections import Counter
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from scripts.m70_segments import load, key, example, PITCH, PIXEL_UM, reference, np, DEFAULT, LIMITS
from scripts.field_common import L, GEOMETRIES, TOL, design, refine, assess, replay_center, NUMERICAL_RESERVE
from scripts.m69_focal import compare, EXTRA
from astrotrack.center_tracking import sensor_prior
from astrotrack.star_prediction import infer

OUT=ROOT/"results/M2-71/preview"
SETS={"first3":[0,1,2],"first4":[0,1,2,3],"spaced3":[0,3,4],"middle3":[0,2,3]}
CENTER_TOL=.01
EDGE_TOL=.05


def prefix(data,indices):
    # Synthetic stationary phone and gravity sample with the same realization
    # of sensor noise at each candidate cutoff. Never retime real records.
    if data["session_id"]!="synthetic-center-56":
        raise ValueError("only synthetic fixtures can be resampled")
    frames=[data["frames"][i] for i in indices]
    stamp=frames[-1]["sample_ns"]+10**9
    return dict(data,frames=frames,target_ns=stamp,
                phone=dict(data["phone"],sample_ns=stamp),camera_up=dict(data["camera_up"],sample_ns=stamp))


def estimate(lens, data):
    prior,bound=sensor_prior(data,lens)
    return infer(data,lens,prior,bound,minimum_frames=3)


def evaluate(lens,z,f,t,phase,truth,*,dense=True):
    # No truth inputs used until after proposal and model gate.
    lens=dict(lens,scenario_caps=L["scenario_caps"])
    init=design(lens,z,t,"balanced",GEOMETRIES)
    m=refine(lens,z,init,GEOMETRIES,DEFAULT,keep_initial_roll=True)
    def score(quick):
        return assess(lens,z,f,m,DEFAULT,phase,GEOMETRIES,precision=True,
                      residual_um=TOL-1e-9,quick=quick)
    scorecard=score(True)
    model=scorecard["model_px"]+EXTRA
    def result(status):
        return dict(status=status,model_px=model,seconds=t)
    if scorecard["rejected"] or model>LIMITS[0]:
        return result("model_"+("_".join(scorecard["rejected"]) or "drift"))
    if dense:
        scorecard=score(False)
        finer=max(replay_center(lens,z,m,span=g,grid=81,dt=.125,precision=True) for g in GEOMETRIES)
        model=max(scorecard["model_px"],finer+scorecard["validation_px"]+NUMERICAL_RESERVE)+EXTRA
        if scorecard["rejected"] or model>LIMITS[0]:
            return result("dense_model")
    room=compare(lens,m)
    def measure(full):
        return max(replay_center(lens,truth,m,span=g,grid=49 if dense else 21,
                   dt=.125 if dense else .5,quick=not dense,full=full,projector=reference) for g in GEOMETRIES)
    center=measure(False)
    return dict(result("pass" if center<=.5 else "truth_failed"),center_px=center,full_px=measure(True),
                radial_um=room["radial_reserved_um"],phase_px=scorecard["phase_px"])


def test_case(row):
    name,mm,target,span=key(row)
    d,lens,truth=example(target,lens_key=(name,mm),preview_s=span,seed=0,pixel_ratio=PITCH/PIXEL_UM)
    output=dict(lens=name,mm=mm,target=target,span=span,base_seconds=row["seconds"],
                base_center=row["center_px"],base_full=row["full_px"])
    trials={}
    for policy,ids in SETS.items():
        p=prefix(d,ids)
        duration=(p["frames"][-1]["sample_ns"]-p["frames"][0]["sample_ns"])/1e9
        try:
            z,f=estimate(lens,p)
            r=evaluate(lens,z,f,row["seconds"],p["phase_ms"],truth)
        except (ValueError,ArithmeticError,np.linalg.LinAlgError) as exc:
            r=dict(status="blocked_"+str(exc))
        r.update(span=duration,count=len(ids))
        if "center_px" in r:
            r.update(delta_center=r["center_px"]-row["center_px"],delta_full=r["full_px"]-row["full_px"])
        trials[policy]=r
    # Only real prefixes are eligible. Neither reference nor truth can pick the schedule.
    picked="baseline"
    for policy in ("first3","first4"):
        if trials[policy]["status"] in ("pass","truth_failed"):
            picked=policy
            break
    trials["baseline"]=dict(status="pass",span=span,count=5,seconds=row["seconds"],center_px=row["center_px"],
                            full_px=row["full_px"],model_px=row["model_px"],delta_center=0.,delta_full=0.)
    return dict(output,picked=picked,trials=trials)


def stats(rows,name):
    a=[r["trials"][r["picked"] if name=="early" else name] for r in rows]
    passed=[r for r in a if r["status"]=="pass"]
    quality=[r for r in passed if r["delta_center"]<=CENTER_TOL and r["delta_full"]<=EDGE_TOL]
    out=dict(count=len(a),pass_count=len(passed),equal_quality_count=len(quality),
             reject_or_fail=len(a)-len(passed),reasons=dict(Counter(r["status"] for r in a)),
             frames_avg=float(np.mean([r["count"] for r in a])),span_avg=float(np.mean([r["span"] for r in a])))
    if passed:
        for k in ("center_px","full_px","delta_center","delta_full","seconds"):
            out[k]=[float(v) for v in np.percentile([r[k] for r in passed],[0,50,100])]
    return out


def write(rows):
    if len(rows)!=len(load()):
        raise ValueError("incomplete")
    summary=dict(hardware_approved=False,synthetic=True,fixed_duration_from_baseline=True,
                 delta_thresholds_px=[CENTER_TOL,EDGE_TOL])
    for span in (90,180):
        group=[r for r in rows if r["span"]==span]
        summary[span]={k:stats(group,k) for k in (*SETS,"baseline","early")}
        summary[span]["selected"]=dict(Counter(r["picked"] for r in group))
        print(span,summary[span]["selected"],summary[span]["early"])
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf8")
    with (OUT/"comparison.csv").open("w",encoding="utf-8-sig",newline="") as fh:
        w=csv.writer(fh)
        w.writerow(["镜头","焦距","天区","基准预拍秒","请求曝光秒","方案","实际预拍秒","张数","状态",
                    "中央模型px","中央拖线px","全幅最差px","中央变化px","全幅变化px","自适应所选"])
        for r in sorted(rows,key=lambda v:(v["mm"],v["lens"],v["target"],v["span"])):
            for policy,v in r["trials"].items():
                w.writerow([r["lens"],r["mm"],r["target"],r["span"],r["base_seconds"],policy,
                   v["span"],v["count"],v["status"],*[v.get(k,"") for k in
                   ("model_px","center_px","full_px","delta_center","delta_full")],policy==r["picked"]])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,7),default=4)
    parser.add_argument("--summary",action="store_true")
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    path=OUT/"trials.jsonl"
    if not args.summary:
        with ProcessPoolExecutor(args.workers) as pool,path.open("w",encoding="utf8") as f:
            for i,row in enumerate(pool.map(test_case,load()),1):
                f.write(json.dumps(row,allow_nan=False)+"\n")
                f.flush()
                if i%20==0:
                    print(i,row["picked"],flush=True)
    write(list(map(json.loads,path.read_text(encoding="utf8").splitlines())))
