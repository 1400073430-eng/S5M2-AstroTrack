import hashlib,itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.spatial import cKDTree
from astrotrack.sequence_stack import process_sequence
from astrotrack.stacking import rot
from scripts.run_stacking_matrix import catalog,SHAPE
def render(p,flux,seed,t,a,shift,kind):
    rng=np.random.default_rng(seed);c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2])
    scale=1.003 if kind=='scale' else 1.
    q=scale*(p-c)@rot(a).T+c+shift
    rate=np.full(SHAPE,40/15,float);sig=2.2 if kind=='defocus' else 1.15;trail=2.5 if kind=='trail' else .35
    for (x,y),f in zip(q,flux):
        ix,iy=int(round(x)),int(round(y));rad=9
        x0=max(0,ix-rad);x1=min(SHAPE[1],ix+rad+1);y0=max(0,iy-rad);y1=min(SHAPE[0],iy+rad+1)
        if x0>=x1 or y0>=y1:continue
        yy,xx=np.mgrid[y0:y1,x0:x1]
        g=np.mean([np.exp(-((xx-x-d)**2+(yy-y)**2)/(2*sig*sig)) for d in np.linspace(-trail/2,trail/2,9)],axis=0)/(2*np.pi*sig*sig)
        rate[y0:y1,x0:x1]+=f/15*g
    exp=rate*t;im=rng.poisson(exp).astype(np.float32)+rng.normal(0,3,SHAPE).astype(np.float32)
    return im,(exp+9).astype(np.float32),q
def fixture(seed,mode):
    rng=np.random.default_rng(seed+232);p,f=catalog(seed)
    # Clear sky only; no clouds or transparency perturbations.
    ts=[15]*16 if mode=='equal' else [15,5,30,15]*4
    ks=['good']*16
    if mode=='clear_tracking_errors':
        ks[4:7]=['trail']*3;ks[10]='defocus';ks[13]='scale'
    time=10**9;images=[];vs=[];records=[];truth=[]
    for i,(t,k) in enumerate(zip(ts,ks)):
        a=0 if i==0 else np.radians(rng.uniform(-2,2))
        shift=np.zeros(2) if i==0 else np.array([i*1.1,-i*.7])+rng.uniform(-2,2,2)
        im,v,q=render(p,f,seed*100+i,t,a,shift,k)
        digest=hashlib.sha256(np.asarray(im,dtype='<f4').tobytes()).hexdigest()
        end=time+t*10**9
        records.append(dict(session_id=f'synthetic-{seed}-{mode}',frame_sha256=digest,start_ns=str(time),end_ns=str(end),
          start_radius_ns='1000000',end_radius_ns='1000000',time_source='synthetic_independent',independently_bounded=True,linear_calibrated=True,fixed_gain=True))
        images.append(im);vs.append(v);truth.append((k,q))
        gap=float(rng.uniform(1.,3.) if mode!='clear_tracking_errors' else rng.uniform(1.,8.))
        time=end+round(gap*10**9)
    return images,vs,records,truth,p
def run(seed,mode,baseline=False):
    im,v,records,truth,p=fixture(seed,mode)
    _,flux=catalog(seed)
    # Independent short reference for each exposure class, not a fitted
    # reference selected from the target frames by inspecting truth.
    refs={t:[render(p,flux,seed*1000+100+j+t,t,0.,np.zeros(2),'good')[0] for j in range(3)] for t in (5,30)}
    result,m,r=process_sequence(im,v,records,research_baseline=baseline,shape_references=None if baseline else refs,reference_scope='synthetic_independent')
    c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2])
    for row,(k,q) in zip(r['rows'],truth):
        row['truth_kind']=k
        if row['status']=='registered':
            z=(q-c)@rot(row['rotation_rad']).T+np.array(row['translation_xy'])+c
            row['truth_p95_px']=float(np.percentile(np.linalg.norm(z-p,axis=1),95))
    ref=im[0]/15-np.median(im[0]/15);yy,xx=np.indices(SHAPE);dist,_=cKDTree(p).query(np.column_stack((xx.ravel(),yy.ravel())))
    use=(dist.reshape(SHAPE)>8)&(m['integration_s']>=.9*r['accepted_seconds'])
    def noise(x):
        from scipy.ndimage import uniform_filter,gaussian_filter
        good=use&(gaussian_filter(use.astype(float),1.4)>.999)
        t=uniform_filter(np.where(np.isfinite(x),x,0.),size=5)*25
        return float(1.4826*np.median(abs(t[good]-np.median(t[good]))))
    false_accept=sum(a['status']=='registered' and a['truth_kind']!='good' for a in r['rows'])
    false_reject=sum(a['status']!='registered' and a['truth_kind']=='good' for a in r['rows'])
    r.update(seed=seed,mode=mode,false_accept=false_accept,false_reject=false_reject,
      best_pixel_integration_s=float(m['integration_s'].max()),aperture_noise_gain=noise(ref)/noise(result))
    return r,m,result,ref
def main():
    original=[run(s,k,True)[0] for s,k in itertools.product((17,51,92),('equal','mixed','clear_tracking_errors'))]
    pathlib.Path('results/M2-32-before-psf.json').write_text(json.dumps(dict(scope='synthetic baseline without matched PSF reference',runs=original),separators=(',',':'),allow_nan=False)+'\n')
    rows=[]
    for s,k in itertools.product((17,51,92),('equal','mixed','clear_tracking_errors')):
        r,_,_,_=run(s,k);rows.append(r);print({k:v for k,v in r.items() if k!='rows'},flush=True)
    pathlib.Path('results/M2-32.json').write_text(json.dumps(dict(scope='synthetic clear sky, no device',runs=rows),separators=(',',':'),allow_nan=False)+'\n')
if __name__=='__main__':main()
