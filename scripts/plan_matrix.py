"""Reproduce PLAN-01 low-profile candidate matrix (offline)."""
import csv,itertools,sys
from pathlib import Path
# Run as "python -m scripts.plan_matrix" from repository root.
from astrotrack.exposure_planner import plan

def main(out):
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['declination_deg','focal_mm','portrait','profile','largest_strict_passing_tested_s','largest_image_passing_tested_s','candidate_count','strict_count','image_count','60s_strict_pass','60s_image_screen_pass','60s_blockers'])
        for d,fo,ori in itertools.product((-75,-30,0,15,30,45,60,75,85,90),(20,24),(False,True)):
            r=plan(d,fo,ori)
            a=next(x for x in r['candidates'] if x['seconds']==60)
            w.writerow([d,fo,ori,r['profile'],r['largest_strict_passing_tested_s'],r['largest_image_passing_tested_s'],len(r['candidates']),len(r['strict_passing_candidates_s']),len(r['image_passing_candidates_s']),a['strict_pass'],a['image_screen_pass'],';'.join(a['strict_blockers'])])
if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('results/PLAN-01-grid.csv'))
