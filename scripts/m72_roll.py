"""Fixed-duration, paired noise, multi-roll controls for the synthetic sky benchmark."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.m72_sky import (np,math,OUT,ERRORS,estimate,evaluate,PROFILES,fixture,
    diagnostic,pointing,half_cone,visibility,csv,json,argparse,ProcessPoolExecutor,Counter)
from scripts.m71_preview import load,prefix,SETS
from scripts.m70_pixels import SELECT

LENSES={(name,mm) for name,mm,_ in SELECT}|{("Lumix S 24/F1.8",24)}
SKY={"M31":(42.,41.26875),"M42":(-8.,-5.391)}


def jobs():
    return [(r["lens"],r["mm"],r["target"],ha,roll,math.floor(8*r["seconds"])/10)
        for r in sorted(load(),key=lambda r:(r["mm"],r["target"],r["lens"]))
        if r["preview_s"]==90 and (r["lens"],r["mm"]) in LENSES
        for ha in (-1.6,0.,1.6) for roll in range(-180,180,30)]


def run(job):
    name,mm,target,ha,roll,t=job
    p=next(p for p in PROFILES if (p["model"],p["focal"])==(name,mm))
    lat,dec=SKY[target]
    cam,az,alt=pointing(lat,dec,ha,roll)
    row=dict(lens=name,mm=mm,target=target,lat=lat,dec=dec,ha=ha,roll=roll,az=az,alt=alt,
             seconds=t,preview_s=90,seed=7200+mm)
    assert visibility(alt,half_cone(p))=="clear"
    data,lens,truth=fixture(row,(lat,dec,roll,cam))
    for tag,d in [("five",data),("three",prefix(data,SETS["spaced3"]))]:
        try:
            z,f=estimate(lens,d)
            r=evaluate(lens,z,f,t,d["phase_ms"],truth,dense=False)
        except ERRORS as exc:
            r=dict(status="pre_or_plan_error",reason=diagnostic(exc))
        row.update({tag+"_"+k:v for k,v in r.items() if k!="seconds"})
    if row["five_status"]==row["three_status"]=="pass":
        row["delta_center"]=row["three_center_px"]-row["five_center_px"]
        row["delta_full"]=row["three_full_px"]-row["five_full_px"]
    return row


def summary(out):
    rows=list(map(json.loads,(out/"roll.jsonl").read_text(encoding="utf8").splitlines()))
    if [tuple(r[k] for k in ("lens","mm","target","ha","roll","seconds")) for r in rows]!=jobs():
        raise ValueError("job mismatch")
    with (out/"roll.csv").open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
    paired=[r for r in rows if "delta_center" in r]
    def stats(tag):
        ok=[r for r in rows if r[tag+"_status"]=="pass"]
        return dict(counts=dict(Counter(r[tag+"_status"] for r in rows)),
            worst_center=max((r[tag+"_center_px"] for r in ok),default=None),
            worst_full=max((r[tag+"_full_px"] for r in ok),default=None))
    s=dict(synthetic=True,hardware_approved=False,total=len(rows),five=stats("five"),three=stats("three"),
           paired=len(paired),agree=sum(r["delta_center"]<=.01 and r["delta_full"]<=.05 for r in paired),
           exceed_center=sum(r["delta_center"]>.01 for r in paired),
           exceed_full=sum(r["delta_full"]>.05 for r in paired),
           max_center_increase=max((r["delta_center"] for r in paired),default=None),
           max_full_increase=max((r["delta_full"] for r in paired),default=None),
           only_five=sum(r["five_status"]=="pass" and r["three_status"]!="pass" for r in rows),
           only_three=sum(r["five_status"]!="pass" and r["three_status"]=="pass" for r in rows))
    (out/"roll.json").write_text(json.dumps(s,indent=2,allow_nan=False),encoding="utf8")
    print(s)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,7),default=4)
    parser.add_argument("--summary",action="store_true")
    parser.add_argument("--out",type=Path,default=OUT)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    if not args.summary:
        with (args.out/"roll.jsonl").open("x",encoding="utf8") as f, ProcessPoolExecutor(args.workers) as pool:
            for n,row in enumerate(pool.map(run,jobs()),1):
                f.write(json.dumps(row,allow_nan=False)+"\n")
                f.flush()
                if n%72==0:
                    print(n,flush=True)
    summary(args.out)
