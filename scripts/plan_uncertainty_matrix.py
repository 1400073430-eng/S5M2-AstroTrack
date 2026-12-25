"""Reproduce signed geometry stress comparisons without hardware communication."""
import csv,sys
from pathlib import Path
from astrotrack.exposure_planner import plan

def main(out):
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['dec_deg','focal_mm','portrait','dec_span_deg','seconds','baseline_strict','stress_strict','baseline_image','stress_image','baseline_model_px','stress_model_px','baseline_joint_px','stress_joint_px','stress_blockers','worst_model_variant'])
        for dec,span in [(d,0) for d in (-90,-75,0,15,30,75,85,89,90)]+[(90,1)]:
            durations=[5,10,13,15,25,30,45,60,90,120] if span==0 else [60,120]
            a=plan(dec,24,durations=durations,dec_span=span)
            b=plan(dec,24,durations=durations,dec_span=span,signed_uncertainty=True)
            for x,y in zip(a['candidates'],b['candidates']):
                w.writerow([dec,24,False,span,x['seconds'],x['strict_pass'],y['strict_pass'],x['image_screen_pass'],y['image_screen_pass'],round(x['model_px'],9),round(y['model_px'],9),round(x['joint_px'],9),round(y['joint_px'],9),';'.join(y['strict_blockers']),str(y['worst_case_sources']['model']['geometry_signs'])])
            f.flush()
            print(dec,span,a['largest_strict_passing_tested_s'],b['largest_strict_passing_tested_s'],flush=True)
def boundary(out):
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['dec_deg','seconds','baseline_strict','stress_strict','baseline_model_px','stress_model_px'])
        for d,ds in [(0,[13,13.5,14]),(15,[13.5,14,14.5]),(30,[15,15.5,16]),(75,[47,48,49,50]),(-75,[48,50,52,54])]:
            a=plan(d,24,durations=ds);b=plan(d,24,durations=ds,signed_uncertainty=True)
            for x,y in zip(a['candidates'],b['candidates']):
                w.writerow([d,x['seconds'],x['strict_pass'],y['strict_pass'],round(x['model_px'],9),round(y['model_px'],9)])

if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('results/PLAN-02-grid.csv'))
    boundary(Path(sys.argv[2]) if len(sys.argv)>2 else Path('results/PLAN-02-boundary.csv'))
