import argparse,csv,itertools,json
from pathlib import Path
from .model import evaluate

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results"))
    a=ap.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    summaries=[]
    for dec,focal,dur,portrait in itertools.product((0,45,75),(20,24),(60,120),(False,True)):
        result,rows=evaluate(dec,focal,dur,portrait)
        name=f"d{dec}_f{focal}_t{dur}_{'P' if portrait else 'L'}"
        with (a.output/(name+".csv")).open("w",newline="",encoding="utf8") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
        summaries.append({"case":name,**result})
    (a.output/"summary.json").write_text(json.dumps(summaries,indent=2,allow_nan=False)+"\n")
    print(f"{len(summaries)} geometric cases; max spherical cross-check {max(x['oracle_max_px'] for x in summaries):.3g} px")
if __name__=="__main__":
    main()
