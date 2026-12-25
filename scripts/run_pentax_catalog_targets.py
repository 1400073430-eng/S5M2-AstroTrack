"""Exact published K-1 target grid; reuses prior 300s data, computes missing target durations."""
import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from scripts.run_panasonic_l_catalog import PROFILES,eval_one
REF={0:{50:300,100:170,200:80},45:{50:300,100:280,200:140},90:{50:300,100:300,200:300}}
def main():
 old=json.loads(pathlib.Path('results/M2-43-lens-catalog.json').read_text())['rows']
 ix={(r['model'],r['focal'],r['roi'],r['dec'],r['seconds']):r for r in old if r['status']=='ideal_geometry_only'}
 rows=[];skipped=[]
 for l in PROFILES:
  f=l['focal'];category=50 if f<=50 else f
  if category not in REF[0]:
   skipped.append((l['model'],f));continue
  for roi,dec in itertools.product((1,2/3),(0,45,90)):
   dur=REF[dec][category];key=(l['model'],f,roi,dec,dur)
   reuse=key in ix
   data=ix[key] if reuse else eval_one(l,roi,dec,dur,True)
   rows.append(dict(model=l['model'],focal=f,roi=roi,dec=dec,seconds=dur,reused_prior=reuse,**{k:data[k] for k in ('geom_max_px','geom_p90_px','pair_lower_px','radial_mm','roll_deg')}))
 out=dict(scope='published K-1 target time comparisons using ideal S52 optical model; not vendor acceptance criteria',rows=rows,skipped_no_exact_target=skipped)
 pathlib.Path('results/M2-44-benchmark.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('rows',len(rows),'reused',sum(r['reused_prior'] for r in rows),'no exact',len(skipped))
 for roi,dec in itertools.product((1,2/3),(0,45,90)):
  a=[r for r in rows if r['roi']==roi and r['dec']==dec]
  print(roi,dec,len(a),*[sum(r['geom_max_px']<=t for r in a) for t in (.5,1,2)])
if __name__=='__main__':main()
