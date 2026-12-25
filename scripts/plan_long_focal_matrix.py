"""Offline 14–500mm comparison. No actual mechanism parameters."""
import csv,itertools,sys
from pathlib import Path
from astrotrack.exposure_planner import plan

def main(out):
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['focal_mm','dec_deg','seconds','strict_pass','image_screen_pass','model_px','timing_px','execution_px','joint_px','median_px','p90_px','radial_mm','roll_deg','range_screen'])
        settings=[(fo,d,[60]) for fo,d in itertools.product((14,16,20,24,28,35,50,70,85,100,135,200,300,400,500),(0,30,75))]
        settings += [(500,d,[2,5,10,15,30,60,120]) for d in (0,15,30,45,60,75,85,90)]
        for fo,d,durations in settings:
            r=plan(d,fo,durations=durations,signed_uncertainty=True)
            for x in r['candidates']:
                w.writerow([fo,d,x['seconds'],x['strict_pass'],x['image_screen_pass'],*[round(x[k+'_px'],9) for k in ('model','timing','execution','joint','median','p90')],round(x['range_demand']['radial_mm'],9),round(x['range_demand']['roll_deg'],9),x['range_screen']])
            f.flush()
            if fo==500:print(fo,d,durations,r['largest_strict_passing_tested_s'],r['largest_image_passing_tested_s'],flush=True)
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('results/PLAN-03-grid.csv'))
