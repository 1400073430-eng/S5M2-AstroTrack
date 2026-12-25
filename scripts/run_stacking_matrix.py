import json,itertools,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from astrotrack.stacking import process,rot,stars
SHAPE=(384,512)
def catalog(seed):
    rng=np.random.default_rng(seed)
    p=[]
    while len(p)<180:
        a=rng.uniform([20,20],[SHAPE[1]-20,SHAPE[0]-20])
        if all(np.linalg.norm(a-b)>11 for b in p):p.append(a)
    p=np.asarray(p);flux=np.r_[rng.uniform(2500,8000,65),rng.uniform(100,500,115)]
    return p,flux
def render(p,flux,seed,angle,shift,kind,trail_px=None,scale=1.):
    rng=np.random.default_rng(seed);c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2])
    q=scale*(p-c)@rot(angle).T+c+shift
    im=np.zeros(SHAPE,float);sig=1.15 if kind!='defocus' else 2.3;trail=(5.0 if kind=='trail' else .35) if trail_px is None else trail_px
    for (x,y),f in zip(q,flux):
        if kind=='cloud' and rng.random()<.95:continue
        ix,iy=int(round(x)),int(round(y));rad=9
        x0=max(0,ix-rad);x1=min(SHAPE[1],ix+rad+1);y0=max(0,iy-rad);y1=min(SHAPE[0],iy+rad+1)
        if x0>=x1 or y0>=y1:continue
        yy,xx=np.mgrid[y0:y1,x0:x1]
        g=np.mean([np.exp(-((xx-x-d)**2+(yy-y)**2)/(2*sig*sig)) for d in np.linspace(-trail/2,trail/2,9)],axis=0)/(2*np.pi*sig*sig)
        im[y0:y1,x0:x1]+=f*g
    im=rng.poisson(im+40.).astype(float)+rng.normal(0.,3.,SHAPE)
    if kind=='cosmic':
        y=rng.integers(0,SHAPE[0],100);x=rng.integers(0,SHAPE[1],100);im[y,x]+=rng.uniform(400,2000,100)
    return im
def run(seed,mode):
    rng=np.random.default_rng(seed+10);p,flux=catalog(seed)
    kinds=['good']*16
    if mode=='mixed':kinds[4]='trail';kinds[7]='defocus';kinds[10]='cloud';kinds[13]='cosmic'
    if mode=='drift':kinds[5]='trail';kinds[11]='cloud'
    data=[];truth=[]
    for i,k in enumerate(kinds):
        a=0 if i==0 else np.radians(rng.uniform(-2.2,2.2));shift=np.zeros(2) if i==0 else (np.array([1.4*i,-.9*i])+rng.uniform(-1,1,2) if mode=='drift' else rng.uniform(-18,18,2))
        data.append(render(p,flux,seed*100+i,a,shift,k))
        truth.append((a,shift))
    stack,n,rows=process(data)
    c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2]);good={'good','cosmic'};errs=[]
    for row,kind,(a,t) in zip(rows,kinds,truth):
        row['truth_kind']=kind;row['truth_good']=kind in good
        if row['status']=='registered':
            pts=(p-c)@rot(a).T+t
            err=np.linalg.norm(pts@rot(row['rotation_rad']).T+row['translation_xy']-(p-c),axis=1)
            row['truth_p95_px']=float(np.percentile(err,95));errs.append(row['truth_p95_px'])
    yy,xx=np.indices(SHAPE);xy=np.column_stack((xx.ravel(),yy.ravel()))
    dist,_=cKDTree(p).query(xy);mask=(dist.reshape(SHAPE)>8)&(n>=.9*sum(r['status']=='registered' for r in rows))
    ref=data[0]-np.median(data[0]);sigma=lambda x:float(1.4826*np.median(abs(x-np.median(x))))
    # Interpolation correlates neighboring noise. Measure integrated blank
    # apertures as well as per-pixel noise, using locations independent of registration.
    def apnoise(a):
        from scipy.ndimage import uniform_filter
        valid=mask & (gaussian_filter(mask.astype(float),1.4)>.999)
        y=uniform_filter(np.where(np.isfinite(a),a,0.),size=5)*25
        return sigma(y[valid])
    accepted=sum(r['status']=='registered' for r in rows)
    naive=np.mean([x-np.median(x) for x in data],axis=0)
    # Evaluate the identical 65 bright truth positions, not different
    # detector-selected populations. Truth is withheld from registration.
    def same_star(a):
        fluxes=[];widths=[]
        for x,y in p[:65]:
            i,j=int(round(x)),int(round(y));v=a[j-5:j+6,i-5:i+6]
            if not np.isfinite(v).all():continue
            bg=np.median(np.r_[v[0],v[-1],v[:,0],v[:,-1]])
            w=np.maximum(v-bg,0.);Y,X=np.indices(v.shape)
            fluxes.append(np.sum(v[3:8,3:8]-bg))
            cx=(w*X).sum()/w.sum();cy=(w*Y).sum()/w.sum()
            widths.append(2.355*np.sqrt(np.sum(w*((X-cx)**2+(Y-cy)**2))/(2*w.sum())))
        return float(np.median(fluxes)),float(np.median(widths))
    f0,w0=same_star(ref);fs,ws=same_star(stack)
    return dict(same_star_aperture_flux_ratio=fs/f0,same_star_width_ratio=ws/w0,same_star_snr_gain=(fs/f0)*apnoise(ref)/apnoise(stack),seed=seed,mode=mode,accepted=accepted,total=len(rows),good=sum(r['truth_good'] for r in rows),
        false_accept=sum(r['status']=='registered' and not r['truth_good'] for r in rows),
        false_reject=sum(r['status']!='registered' and r['truth_good'] for r in rows),
        worst_truth_p95_px=max(errs),background_noise_gain=sigma(ref[mask])/sigma(stack[mask]),
        aperture_noise_gain=apnoise(ref)/apnoise(stack),coverage_ge90=float(mask.sum()/max(1,(dist>8).sum())),
        ref_fwhm_proxy=float(np.median(stars(data[0])[:,2])),stack_fwhm_proxy=float(np.median(stars(np.nan_to_num(stack,nan=0.))[:,2])),
        naive_detected=len(stars(naive)),stack_detected=len(stars(np.nan_to_num(stack,nan=0.))),rows=rows)
def challenges(strict=True,seeds=(17,51,92,109,123)):
    from astrotrack.stacking import register
    rows=[]
    for seed,(name,trail,scale) in itertools.product(seeds,(('mild_trail',1.5,1.),('medium_trail',2.5,1.),('scale_0p3pct',.35,1.003),('scale_1pct',.35,1.01))):
        p,f=catalog(seed);c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2])
        ref=render(p,f,seed*100,0,np.zeros(2),'good')
        ims=[ref,render(p,f,seed*100+1,0,np.zeros(2),'good'),render(p,f,seed*100+2,0,np.zeros(2),'good'),
             render(p,f,seed*100+3,.018,np.array([8.,-5.]),'good',trail_px=trail,scale=scale)]
        _,_,rr=process(ims,strict_quality=strict);r=rr[-1];row=dict(seed=seed,case=name,status=r['status'],injected_trail_px=trail,scale=scale,trail_proxy_px=r.get('trail_proxy_px'),estimated_scale=r.get('estimated_scale'))
        if r['status']=='registered':
            q=scale*(p-c)@rot(.018).T+np.array([8.,-5.])
            e=np.linalg.norm(q@rot(r['rotation_rad']).T+np.asarray(r['translation_xy'])-(p-c),axis=1)
            row['truth_p95_px']=float(np.percentile(e,95))
        rows.append(row)
    return rows
def main():
    pathlib.Path('results/M2-30-before-gate.json').write_text(json.dumps(challenges(False,(17,51,92)),separators=(',',':'),allow_nan=False)+'\n')
    out=[run(s,m) for s,m in itertools.product((17,51,92),('nominal','mixed','drift'))]
    pathlib.Path('results/M2-30.json').write_text(json.dumps(dict(scope='synthetic equal subframes only',runs=out,challenges=challenges()),separators=(',',':'),allow_nan=False)+'\n')
    for r in out:print({k:v for k,v in r.items() if k!='rows'},flush=True)
if __name__=='__main__':main()
