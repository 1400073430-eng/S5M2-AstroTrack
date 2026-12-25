"""M2-47: public RAW extent checks and synthetic preview-guided native tiles.
No camera commands, no real stellar measurement, no IBIS capability asserted.
"""
import argparse, hashlib, itertools, json, math, pathlib, sys, time
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.ndimage import label,find_objects
from scipy.spatial import cKDTree
from scripts.run_pixel_preshot_feedback import (W,H,C,TIMES,PROFILES,predict,orient_stage,angle_params,render,detect,fit_feedback,roi_grid)
from astrotrack.raw_ingest import green_preview

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def raw_check(root):
    import rawpy
    references=json.loads(pathlib.Path('evidence/M2-22-sources.json').read_text())['raw_sources']
    rows=[]
    for ref in references:
        path=root/ref['file']
        if not path.exists():
            rows.append(dict(name=ref['file'],status='missing'));continue
        digest=sha(path)
        if digest!=ref['sha256']:raise ValueError('source digest mismatch: '+ref['file'])
        with rawpy.imread(str(path)) as raw:
            a=raw.raw_image_visible;full=raw.raw_image
            h,w=a.shape; sz=raw.sizes; x,y=int(sz.left_margin),int(sz.top_margin)
            pattern=raw.raw_colors_visible[:2,:2].copy()
            checks=[]
            # Pixel-parity and coordinates must survive arbitrary even/odd ROI origins.
            for u,v in [(0,0),(1,1),(w//3,h//3),(w//2+1,h//2),(w-67,h-65)]:
                u,v=int(u),int(v);tw,th=64,64
                direct=a[v:v+th,u:u+tw]
                sensor=full[y+v:y+v+th,x+u:x+u+tw]
                phase=pattern[(np.arange(2)+v)%2][:,(np.arange(2)+u)%2]
                colors=raw.raw_colors_visible[v:v+2,u:u+2]
                g,mapping=green_preview(direct,phase,raw.color_desc,raw.black_level_per_channel,1)
                manual=np.zeros((th//2,tw//2),float)
                for ii,jj in itertools.product(range(2),repeat=2):
                    ch=int(colors[ii,jj])
                    if raw.color_desc[ch:ch+1]==b'G':
                        manual+=(direct[ii::2,jj::2].astype(float)-raw.black_level_per_channel[ch])/2
                checks.append(dict(xy=[u,v],sensor_xy=[u+x,v+y],phase_equal=bool(np.array_equal(phase,colors)),pixel_equal=bool(np.array_equal(direct,sensor)),green_max_abs=float(np.max(np.abs(g-manual))),green_center=mapping['raw_xy_origin']))
            shape_ok=full.shape==(int(sz.raw_height),int(sz.raw_width)) and x+w<=full.shape[1] and y+h<=full.shape[0]
            checks_ok=shape_ok and all(c['phase_equal'] and c['pixel_equal'] and c['green_max_abs']==0 for c in checks)
            # Fixed ordinary 24MP 3:2 profile expects the visible sensor grid,
            # which is not necessarily the nominal exported 6000x4000.
            native_24mp=(23_000_000<=w*h<=26_000_000 and abs(w/h-1.5)<.04)
            rows.append(dict(name=ref['file'],url=ref['url'],sha256=digest,bytes=path.stat().st_size,visible_wh=[w,h],full_wh=[full.shape[1],full.shape[0]],visible_origin=[x,y],flip_not_applied=int(sz.flip),pattern=pattern.tolist(),color_desc=raw.color_desc.decode(),white=int(raw.white_level),black=list(map(int,raw.black_level_per_channel)),checks=checks,checks_ok=bool(checks_ok),ordinary_24mp_candidate=bool(native_24mp and checks_ok),rawpy=rawpy.__version__,libraw=list(rawpy.libraw_version)))
    return rows

def tiles(raw,preview_dets,radius=24):
    """Use each current-frame preview detection, not truth stars, to select ROI.
    Shared background estimated as in the full-frame detector.
    """
    med=float(np.median(raw[::16,::16]));sig=max(1.,float(1.4826*np.median(abs(raw[::16,::16]-med))))
    out=[]; pixels=0; visited=[]
    for px,py,_ in preview_dets:
        x,y=map(int,np.round([px+C[0],py+C[1]]))
        x0,x1=max(0,x-radius),min(W,x+radius+1);y0,y1=max(0,y-radius),min(H,y+radius+1)
        if x1<=x0 or y1<=y0:continue
        # Count repeated reads conservatively; does not count full-frame preview creation.
        z=raw[y0:y1,x0:x1];pixels+=z.size
        lab,_=label(z>med+5*sig)
        for i,sl in enumerate(find_objects(lab),1):
            if sl is None:continue
            mask=lab[sl]==i
            if not 3<=mask.sum()<=130:continue
            yy,xx=np.indices(mask.shape);ww=np.maximum(z[sl]-med,0)*mask
            flux=float(ww.sum())
            if flux<=0:continue
            xx0=float((xx*ww).sum()/flux+sl[1].start+x0);yy0=float((yy*ww).sum()/flux+sl[0].start+y0)
            ix,iy=int(round(xx0)),int(round(yy0))
            if ix<4 or iy<4 or ix>=W-4 or iy>=H-4:continue
            yy,xx=np.mgrid[iy-3:iy+4,ix-3:ix+4]
            ww=np.maximum(raw[iy-3:iy+4,ix-3:ix+4]-med,0)
            px2=float((xx*ww).sum()/ww.sum()); py2=float((yy*ww).sum()/ww.sum())
            if any((px2-u)**2+(py2-v)**2<1 for u,v in visited):continue
            visited.append((px2,py2));out.append([px2-C[0],py2-C[1],flux])
            pixels+=49
    return np.array(sorted(out,key=lambda q:-q[2])[:250],float).reshape(-1,3),pixels

def run(l,seed,weak,fault):
    rng=np.random.default_rng(seed+1000);truth=np.array([41.26875,0.,math.log(l['focal']/50)+.002,1.08])
    stars=[]
    for _ in range(4000):
        q=rng.uniform([-2750,-1750],[2750,1750])
        if not stars or min(np.linalg.norm(np.asarray(stars)-q,axis=1))>100:stars.append(q)
        if len(stars)==150:break
    p=np.array(stars);flux=np.exp(rng.uniform(np.log(150 if weak else 600),np.log(1800 if weak else 8000),len(p)))
    truth_positions=predict(p,TIMES,l['abc'],truth)
    ori,_=orient_stage(l,seed,'normal',41.26875,0)
    assert ori['status']=='conditional'
    prior=[*angle_params(ori['axis']),math.log(l['focal']/50),1.]
    all_d={'full':[],'tile5':[],'tile10':[]}; full_times=[]; tile_times={5:[],10:[]}; preview_times={5:[],10:[]}; areas={5:[],10:[]}
    for i,pos in enumerate(truth_positions):
        raw=render(pos,flux,seed*100+i,weak,fault)
        tick=time.perf_counter();all_d['full'].append(detect(raw,1));full_times.append(time.perf_counter()-tick)
        for b in (5,10):
            tick=time.perf_counter()
            preview=raw.reshape(H//b,b,W//b,b).sum(axis=(1,3),dtype=np.float32)
            prev=detect(preview,b);preview_times[b].append(time.perf_counter()-tick)
            tick=time.perf_counter();d,n=tiles(raw,prev);tile_times[b].append(time.perf_counter()-tick)
            areas[b].append(n/(H*W));all_d['tile'+str(b)].append(d)
        del raw
    chk=roi_grid(l['focal'],1,19);actual=predict(chk,[300],l['abc'],truth)
    def err(a):return float(np.percentile(np.linalg.norm(predict(chk,[300],l['abc'],a)-actual,axis=-1),95))
    rows=[]
    for name,d in all_d.items():
        res=fit_feedback(d,truth_positions,l,prior,1)
        b=int(name[4:]) if name.startswith('tile') else None
        timing=full_times if b is None else (np.array(tile_times[b])+np.array(preview_times[b])).tolist()
        rows.append(dict(model=l['model'],focal=l['focal'],seed=seed,weak=weak,fault=fault,method=name,prior_error=err(prior),selected_error=err(res.get('selected',prior)),**res,frame_time_s=timing,roi_fraction=areas[b] if b else [1]*len(TIMES),preview_time_s=preview_times[b] if b else [],tile_time_s=tile_times[b] if b else []))
    return rows

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--raw-dir',type=pathlib.Path,required=True);args=parser.parse_args()
    rr=raw_check(args.raw_dir)
    print('RAW',[(x['name'],x.get('visible_wh'),x.get('checks_ok'),x.get('ordinary_24mp_candidate')) for x in rr],flush=True)
    ls=[next(x for x in PROFILES if x['model']==m and x['focal']==f) for m,f in [('Lumix S 50/F1.4',50),('LUMIX S 28-200/F4-7.1',200)]]
    rows=[]
    for l,seed,weak,fault in itertools.product(ls,range(2),(False,True),(False,True)):
        a=run(l,seed,weak,fault);rows.extend(a)
        print('case',l['focal'],seed,weak,fault,[(r['method'],r['status'],r['matched'],round(r['selected_error'],3)) for r in a],flush=True)
    summary=[]
    for method in ['full','tile5','tile10']:
        v=[x for x in rows if x['method']==method]
        summary.append(dict(method=method,n=len(v),adopted=sum(r['status']=='feedback' for r in v),matches_median=float(np.median([r['matched'] for r in v])),p95_median=float(np.median([r['selected_error'] for r in v])),roi_fraction_median=float(np.median([x for r in v for x in r['roi_fraction']])),frame_time_median_s=float(np.median([t for r in v for t in r['frame_time_s']])),worsened_vs_prior=sum(r['selected_error']>r['prior_error']+1e-6 for r in v)))
    # Independent real exposure timestamps not available. Equator/on-axis planning only.
    timing=[dict(focal_mm=f,star_speed_px_s=6000/36*f*7.292115e-5,offset_for_015px_ms=1000*.15/(6000/36*f*7.292115e-5)) for f in [14,24,35,50,100,200,300,500]]
    result=dict(scope='Public licensed RAW extent/tiles, real daytime files not star images; synthetic star positions for matching; no actual exposure clock or camera tracking',raw=rr,rows=rows,summary=summary,timing_sanity=timing)
    pathlib.Path('results/M2-47-native-tiles.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('SUMMARY',summary,flush=True)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(12,4.2));names=['Full RAW grid','5x preview + ROI','10x preview + ROI'];colors=['#65748b','#2b855d','#247cc0']
    for ax,key,title in zip(axes,['roi_fraction_median','frame_time_median_s','p95_median'],['Native fine-scan pixels (%)','Detection time incl. preview (ms)','300 s prediction P95 median (px)']):
        vals=[r[key]*(100 if key.startswith('roi') else 1000 if key.startswith('frame') else 1) for r in summary]
        bars=ax.bar(range(3),vals,color=colors);ax.set_xticks(range(3),names,rotation=22,ha='right');ax.set_title(title,fontsize=10);ax.bar_label(bars,fmt='%.2f',padding=3,fontsize=9);ax.set_ylim(0,max(vals)*1.22)
    fig.suptitle('M2-47 | Synthetic native-pixel pre-shot comparison (16 sequences)',fontsize=13);fig.tight_layout()
    fig.savefig('M2-47-native-tiles.png',dpi=160,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':main()
