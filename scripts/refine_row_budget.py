"""Half-step recheck of selected longest-pass and adjacent candidate cases."""
import concurrent.futures,itertools,json
from pathlib import Path
from astrotrack.row_joint_budget import evaluate

def read(f):
    d=json.loads(Path(f'results/M2-21-{f}.json').read_text());return [dict(zip(d['columns'],r)) for r in d['rows']]

def worker(old):
    n=evaluate(old['dec_deg'],old['focal_mm'],old['seconds'],old['portrait'],old['profile'],old['scan_ms'],old['mode'],.05)
    keys=('model_px','timing_px','execution_px','sum_px','direct_center_max_px','corner_max_px')
    return dict(focal_mm=old['focal_mm'],dec_deg=old['dec_deg'],seconds=old['seconds'],scan_ms=old['scan_ms'],mode=old['mode'],
           old_pass=old['strict_pass'],new_pass=n['strict_pass'],max_delta_px=max(abs(old[k]-n[k]) for k in keys),
           old_sum_px=old['sum_px'],new_sum_px=n['sum_px'])
def main():
    selected=[]
    for f in (24,100,500):
        allrows=read(f)
        for d,(s,m) in itertools.product((0,15,30,60,75,90),((0,'window'),(30,'window'),(30,'extended'))):
            a=sorted([r for r in allrows if r['dec_deg']==d and r['scan_ms']==s and r['mode']==m],key=lambda r:r['seconds'])
            ok=[r for r in a if r['strict_pass']]
            if not ok:selected.append(a[0]);continue
            best=ok[-1];selected.append(best)
            further=[r for r in a if r['seconds']>best['seconds']]
            if further:selected.append(further[0])
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as p:r=list(p.map(worker,selected))
    Path('results/M2-21-refine.json').write_text('{"rows":[\n'+',\n'.join(json.dumps(x,separators=(',',':')) for x in r)+'\n]}\n')
if __name__=='__main__':main()
