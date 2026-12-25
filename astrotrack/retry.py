"""M1-05 bounded retry with frozen gate; synthetic drift stress separately."""
import argparse,itertools,json
from pathlib import Path
from .three_frame import run_case

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--output",type=Path,default=Path("results/M1-05.json"))
    p.add_argument("--quick",action="store_true")
    a=p.parse_args()
    cases=list(itertools.product((0,45,75),(20,24),(60,120),(False,True),range(25)))
    stress=list(itertools.product((0,45,75),(20,24),(60,120),(False,True),(30,31)))
    if a.quick:cases=cases[:2];stress=stress[:1]
    r=[]
    for args in cases:
        r.append({**run_case(*args,retry=True),"cohort":"repeated" if args[-1]<20 else "new"})
    for args in stress:
        r.append({**run_case(*args,retry=True,persistent=True),"cohort":"persistent"})
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(f"{len(cases)} nominal cases + {len(stress)} persistent-drift cases")
if __name__=="__main__":main()
