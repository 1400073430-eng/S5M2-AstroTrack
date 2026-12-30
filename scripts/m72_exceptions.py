"""Dense follow-up of matched roll outliers. No changes to original results."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.m72_roll import (OUT,SKY,pointing,fixture,prefix,SETS,estimate,evaluate,math,
                              ProcessPoolExecutor,json,argparse,Counter)


def check(row):
    lat,dec=SKY[row["target"]]
    cam=pointing(lat,dec,row["ha"],row["roll"])[0]
    d,lens,truth=fixture(row,(lat,dec,row["roll"],cam))
    obs=[estimate(lens,data) for data in [d,prefix(d,SETS["spaced3"])]]
    trials=[]
    factors=[1.] if "delta_center" in row else [.95,.9,.8,.7]
    for factor in factors:
        t=math.floor(row["seconds"]*factor*10+1e-9)/10
        a,b=[evaluate(lens,z,f,t,d["phase_ms"],truth,dense=True) for z,f in obs]
        result=dict(seconds=t,five=a,three=b)
        trials.append(result)
        # Only the simulated gate is used for duration fallback.
        if all(r["status"] in ("pass","truth_failed") for r in (a,b)):
            result.update(delta_center=b["center_px"]-a["center_px"],delta_full=b["full_px"]-a["full_px"])
            break
    return dict(lens=row["lens"],mm=row["mm"],target=row["target"],roll=row["roll"],ha=row["ha"],
                requested=row["seconds"],reason="quality" if "delta_center" in row else "duration",trials=trials)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=OUT)
    args=parser.parse_args()
    rows=list(map(json.loads,(args.out/"roll.jsonl").read_text(encoding="utf8").splitlines()))
    outliers=[r for r in rows if "delta_center" not in r or r["delta_center"]>.01 or r["delta_full"]>.05]
    if len(rows)!=432:
        raise ValueError("incomplete roll controls")
    with (args.out/"exceptions.jsonl").open("x",encoding="utf8") as fh,ProcessPoolExecutor(3) as pool:
        for row in pool.map(check,outliers):
            fh.write(json.dumps(row,allow_nan=False)+"\n")
            fh.flush()
            v=row["trials"][-1]
            print(row["mm"],row["target"],row["roll"],v["seconds"],v["five"]["status"],v["three"]["status"],v.get("delta_center"),flush=True)
