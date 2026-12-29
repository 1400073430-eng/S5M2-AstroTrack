"""Check matching star fields. Report the optical change needed, never OIS motor travel."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import csv
import json
import hashlib
import statistics as st
from scripts.m70_segments import OUT, ARCHIVE, load, key, PITCH
from scripts.m70_pixels import METHODS


def index(name):
    with (OUT/(name+".csv")).open(encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    result={(r["lens"],int(r["mm"]),r["target"],int(r["preview_s"])):r for r in rows}
    if len(result)!=len(rows):
        raise ValueError("duplicate keys")
    return result


def requirement(r):
    # EC reports max(|change|)-0.5. EE reports max(|change|)/2.
    # For BOTH rays to move at most 0.5 px, their distance may change by <=1 px.
    # Return the smaller necessary change across the two geometry scenarios.
    return min(max(0.,float(r[p+"_edge_center_lower_px"])-.5,
                   2*float(r[p+"_edge_edge_lower_px"])-1) for p in ("nominal","alternate"))


def summarize():
    rigid,base,guard=map(index,["rigid","segments","guarded"])
    records={key(r):r for r in load()}
    proof=json.loads((OUT/"rigid.json").read_text())
    if (not (records.keys()==rigid.keys()==base.keys()==guard.keys()) or
            proof["source_sha256"]!=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()):
        raise ValueError("unmatched archive")
    diff=[]
    combined=[]
    for k in sorted(records,key=lambda x:(x[1],*x)):
        r,b,g=rigid[k],base[k],guard[k]
        seconds=records[k]["seconds"]
        if (not all(float(v)==seconds for v in (r["seconds"],b["total_s"],g["total_s"])) or
                abs(int(g["frames"])*float(g["sub_s"])-seconds)>1e-8 or
                float(g["predicted_with_reserve_px"])>.5 or
                max(float(g[v]) for v in ("center_plus_drift_px","edge_plus_drift_px"))>.5 or
                float(r["lower_px"]) > float(r["edge_endpoint_px"])+1e-7 or
                float(g["center_after_px"])>float(g["center_before_px"]) or
                records[k]["limit_um"]!=1300):
            raise ValueError(k)
        if b["frames"]!=g["frames"]:
            diff.append([*k,int(b["frames"]),int(g["frames"])])
        required=requirement(r)
        combined.append([*k,seconds,round(float(r["lower_px"]),6),round(required,6),
                         round(required*PITCH,6),int(g["frames"]),round(float(g["sub_s"]),6),
                         *[round(float(g[name]),6) for name in ("edge_before_px","edge_after_px",
                           "center_before_px","center_after_px","edge_plus_drift_px","reduction_pct")]])
    with (OUT/"comparison.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.writer(f)
        w.writerow(["镜头","焦距 mm","天区","预拍跨度 s","净积分 s","刚体周边下界 px",
          "必要星对间距变化修正 px","必要星对间距变化修正 µm（非马达行程）","分段数","每段 s",
          "单张外区 px","分段外区 px","单张中心 px","分段中心 px","分段外区另加光学漂移 px","外区降幅 %"])
        w.writerows(combined)
    p=json.loads((OUT/"pixels.json").read_text())
    stats={}
    for region in ("center","edge"):
        rows=[r for r in p["data"] if r["region"]==region]
        if len(rows)!=12:
            raise ValueError(region)
        for r in rows:
            g=guard[r["lens"],r["mm"],r["target"],180]
            if int(g["frames"])!=r["n"] or float(g["total_s"])!=r["seconds"]:
                raise ValueError("mismatched pixel schedule")
        stats[region]={}
        for method in METHODS:
            values={field:st.median(i["noiseless"][method][field] for i in rows)
                for field in ("axis_ratio","major_sigma_px","negative_flux_pct","nrmse")}
            for flux in ("1200","6000"):
                for metric in ("median_nrmse","aperture_median_abs_error_pct","aperture_bias_pct"):
                    values[flux+"_"+metric]=st.median(i["noisy"][flux][metric][method] for i in rows)
            stats[region][method]=values
    result=dict(simulation_only=True,measured_ois_field=False,hardware_approved=False,
                pairs=len(records),changed_counts=diff,rigid=proof["summary"],
                burst=json.loads((OUT/"guarded.json").read_text()),pixel_medians=stats)
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
    return result


if __name__=="__main__":
    r=summarize()
    print(r["changed_counts"])
    for region,m in r["pixel_medians"].items():
        for method,s in m.items():
            print(region,method,[round(v,4) for v in s.values()])
