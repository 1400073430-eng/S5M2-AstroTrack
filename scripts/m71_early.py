"""Same requested exposure for matched five-frame and causal-prefix comparisons."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.m71_preview import (OUT,load,key,estimate,prefix,evaluate,example,PITCH,PIXEL_UM,
    ProcessPoolExecutor,np,math,json,csv,Counter)
from scripts.m70_pixels import SELECT


def run(job):
    row,seed=job
    name,mm,target,span=key(row)
    data,lens,truth=example(target,lens_key=(name,mm),preview_s=span,
        seed=seed,pixel_ratio=PITCH/PIXEL_UM)
    t=math.ceil(9.8*row["seconds"]-1e-8)/10
    def at(n):
        d=prefix(data,list(range(n)))
        try:
            z,f=estimate(lens,d)
            r=evaluate(lens,z,f,t,d["phase_ms"],truth)
        except (ValueError,ArithmeticError,np.linalg.LinAlgError) as e:
            r=dict(status="blocked_"+str(e))
        r.update(n=n,span=(d["frames"][-1]["sample_ns"]-d["frames"][0]["sample_ns"])/1e9)
        return r
    # A request can stop on the first accepted prediction. It cannot see
    # truth, later measurements or the five-frame score when making a choice.
    records={}
    for n in (3,4,5):
        rec=records[n]=at(n)
        if rec["status"] in ("pass","truth_failed"):
            break
    if 5 not in records:
        records[5]=at(5)
    baseline=records[5]
    out=dict(lens=name,mm=mm,target=target,seed=seed,span=span,reference_s=row["seconds"],
             goal_s=t,selected=n,used_span=rec["span"],status=rec["status"],
             baseline_status=baseline["status"],trials=records)
    if baseline["status"]==rec["status"]=="pass":
        out["center_change_px"]=rec["center_px"]-baseline["center_px"]
        out["edge_change_px"]=rec["full_px"]-baseline["full_px"]
    return out


def main():
    profiles={(lens,mm) for lens,mm,_ in SELECT}
    jobs=[(r,seed) for r in load() if (r["lens"],r["mm"]) in profiles
          for seed in ((0,1,2) if r["mm"]==70 else (0,))]
    OUT.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(3) as pool,(OUT/"early.jsonl").open("w",encoding="utf8") as f:
        rows=[]
        for r in pool.map(run,jobs):
            rows.append(r)
            f.write(json.dumps(r,allow_nan=False)+"\n")
            f.flush()
            print(len(rows),r["selected"],r["status"],flush=True)
    summary={}
    for span in (90,180):
        sub=[r for r in rows if r["span"]==span]
        paired=[r for r in sub if "center_change_px" in r]
        summary[span]=dict(total=len(sub),paired=len(paired),stop_counts=dict(Counter(r["selected"] for r in sub)),
            mean_time_s=float(np.mean([r["used_span"] for r in sub])),
            mean_frames=float(np.mean([r["selected"] for r in sub])),
            status=dict(Counter(r["status"] for r in sub)),
            baseline=dict(Counter(r["baseline_status"] for r in sub)),
            max_center_delta=max((r["center_change_px"] for r in paired),default=None),
            max_edge_delta=max((r["edge_change_px"] for r in paired),default=None),
            max_center_px=max((r["trials"][r["selected"]]["center_px"] for r in paired),default=None),
            max_full_px=max((r["trials"][r["selected"]]["full_px"] for r in paired),default=None))
    (OUT/"early.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf8")
    print(summary)


if __name__=="__main__":
    main()
