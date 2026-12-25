import argparse,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from astrotrack.offline_chain import catalog_scene,run_pipeline
def main():
    p=argparse.ArgumentParser();p.add_argument('--index',type=pathlib.Path,required=True);p.add_argument('--preview',action='store_true');a=p.parse_args()
    idx=[a.index/f'index-{i}.fits' for i in range(4109,4120)]
    flags=dict(tripod_fixed=True,ordinary_ibis_off=True,lens_ois_off=True,mode_exclusive=True,offline_only=True)
    rows=[];cache=[]
    for f,ra,dec,seed in ((24,83,-5,33),(200,150,20,34),(500,280,40,35)):
        scene=catalog_scene(a.index/'index-4108.fits',ra,dec,f,seed)
        row,im,b=run_pipeline(scene,idx,seed,flags)
        if row.get('stack',{}).get('status')=='conditional_pass':
            cache.append((scene,b,seed))
            if a.preview:np.savez_compressed(f'/tmp/m233-preview-{f}.npz',single=im[0],stack=im[1],coverage=im[2],focal=f,seconds=row['exposure']['selected_s'])
        rows.append(row)
        print(f,'normal',row.get('pose',{}).get('status'),row.get('exposure',{}).get('selected_s'),row.get('stack',{}).get('status'),row.get('stack',{}).get('accepted'),flush=True)
    if cache:
        scene,b,seed=cache[0]
        for k in flags:
            row,_,_=run_pipeline(scene,idx,seed,dict(flags,**{k:False}),fault='preflight_'+k,cached_blind=b);rows.append(row)
        blank=dict(scene,preview=np.full_like(scene['preview'],100.))
        row,_,_=run_pipeline(blank,idx,seed,flags,fault='blank',cached_blind=b);rows.append(row)
        for fault in ('missing_wcs_bound','pose_conflict','stale_phone','no_exposure','bad_digest','bad_frame'):
            row,_,_=run_pipeline(scene,idx,seed,flags,fault=fault,cached_blind=b);rows.append(row)
    pathlib.Path('results/M2-33.json').write_text(json.dumps(dict(scope='synthetic same catalog, no device',rows=rows),separators=(',',':'),allow_nan=False)+'\n')
    print('successful normals',len(cache),'total normal',3,flush=True)
    for r in rows[3:]:print(r['scenario'],[(k,v.get('status'),v.get('reason')) for k,v in r.items() if isinstance(v,dict)],flush=True)
if __name__=='__main__':main()
