"""E03-03 grouped-star metrology pilot (same-path calibration groups).

Shared model-family evidence and robust length summaries of independently
fitted stars; not a joint raw-pixel fit with a shared trajectory parameter.
"""
import argparse,collections,itertools,json
from pathlib import Path
import numpy as np
from .trail_compare import MODELS,run_case

MIN_STARS=15
BIC_MARGIN=6.
BIAS_ALLOWANCE=.05

def pool(stars,mode,seed=909):
    """Input contains estimates, no truth or simulation coordinates."""
    valid=[x for x in stars if x.get("valid") and all(k in x["fits"] for k in MODELS)]
    n=len(valid)
    if n<MIN_STARS:return {"valid":False,"n":n,"reason":"insufficient_stars"}
    score={k:float(sum(x["fits"][k]["bic"] for x in valid)) for k in MODELS}
    best=min(score,key=score.get)
    plausible=[k for k in MODELS if score[k]-score[best]<=BIC_MARGIN]
    # Same resampling indices across candidate families. This interval
    # measures star-to-star sampling uncertainty, not a physical coverage claim.
    rng=np.random.default_rng(seed)
    idx=rng.integers(0,n,(2000,n))
    summaries={}
    for k in MODELS:
        v=np.array([x["fits"][k]["length"] for x in valid])
        med=float(np.median(v))
        if k=="zero":
            interval=None
        else:
            q=np.percentile(np.median(v[idx],axis=1),[2.5,97.5])
            interval=[max(0.,float(q[0])-BIAS_ALLOWANCE),float(q[1])+BIAS_ALLOWANCE]
        summaries[k]={"median":med,"interval":interval,
                      "mad":float(np.median(abs(v-med)))}
    # A large observed spread flags non-uniformity across stars. This is only
    # a weak heterogeneity screen: a compact median is not proof of same path.
    heterogeneous=summaries[best]["mad"]>.30 if best!="zero" else False
    decision="uncertain"
    if not heterogeneous and "zero" not in plausible:
        lo=min(summaries[k]["interval"][0] for k in plausible)
        hi=max(summaries[k]["interval"][1] for k in plausible)
        if hi<1.25:decision="below"
        elif lo>1.25:decision="above"
    nonuniform=min(score["step"],score["dwell"])+BIC_MARGIN<min(score["zero"],score["linear"])
    return {"valid":True,"n":n,"best":best,"plausible":plausible,"decision":decision,
            "nonuniform_confirmed":bool(nonuniform),"heterogeneous_flag":bool(heterogeneous),
            "score":score,"summary":summaries}

def summarize(group,tag,truth_length,shape,angle):
    return {"group":tag,"shape":shape,"truth_length":truth_length,"angle":angle,
            "stars":len(group),"results":{m:pool([x["out"][m] for x in group],m) for m in ("all_neutral","green")}}

def fresh_group(length,angle,shape,group_id,mixed=False):
    group=[]
    for i,(sigma,flux,phase) in enumerate(itertools.product((.65,1.),(3000,9500),range(4))):
        # Independent disjoint seeds (not just reusing E03-02).
        seed=1000+group_id*20+i
        L=length
        sh=shape
        if mixed:
            L=1. if i%2==0 else 1.5
            sh="linear"
        group.append(run_case(L,angle,sigma,flux,seed,sh))
    return group

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--previous",type=Path,default=Path("results/E03-02.json"))
    ap.add_argument("--output",type=Path,default=Path("results/E03-03.json"))
    ap.add_argument("--quick",action="store_true")
    a=ap.parse_args()
    prev=json.loads(a.previous.read_text())
    groups=collections.defaultdict(list)
    for x in prev:groups[(x["truth_length"],x["shape"],x["angle"])].append(x)
    result=[summarize(g,"prior",L,sh,angle) for (L,sh,angle),g in groups.items()]
    fresh=[];specs=list(itertools.product((1.,1.5),(20,70),("linear","step","dwell")))
    specs += [(0.,20,"linear"),(0.,70,"linear")]
    if a.quick:specs=specs[:1]
    for i,(L,angle,sh) in enumerate(specs):
        g=fresh_group(L,angle,sh,i)
        fresh.extend(g);result.append(summarize(g,"fresh",L,sh,angle))
    if not a.quick:
        for i,angle in enumerate((20,70)):
            g=fresh_group(1.,angle,"linear",100+i,True)
            fresh.extend(g);result.append(summarize(g,"mixed",None,"mixed",angle))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    (a.output.parent/"E03-03-fresh-stars.json").write_text(json.dumps(fresh,allow_nan=False)+"\n")
    print(f"{len(result)} groups; {len(fresh)} newly generated stars")
if __name__=="__main__":main()
