"""Joint residual budgets on row-dependent exposure windows; sampled model only."""
import argparse,itertools,json,math,concurrent.futures
from pathlib import Path
import numpy as np
from .joint_budget import PROFILES,BUDGET,DIRECTIONS,motion,pose,image
from .model import PIXEL_UM,geometry
from .optimize import grid

def window_bounds(t,g):
    """Interpolate the single monotone zero crossing of a sampled edge equation."""
    if np.any(np.diff(g,axis=0)<-1e-12):raise ValueError('nonmonotone sampled row edge')
    if np.any(g[0]>1e-10) or np.any(g[-1]<-1e-10):raise ValueError('edge outside model support')
    # Floating cancellation at exactly t=end+scan/2 must not wrap an edge to index zero.
    g=g.copy();g[0]=np.minimum(g[0],0.);g[-1]=np.maximum(g[-1],0.)
    j=np.argmax(g>=0,axis=0);out=np.empty(g.shape[1]);out[j==0]=t[0]
    for k in np.flatnonzero(j>0):
        i=j[k];a,b=g[i-1,k],g[i,k];out[k]=t[i-1]+(t[i]-t[i-1])*(-a)/(b-a) if b!=a else t[i]
    return out

def masked_support(hist,t,start,end):
    """Directional width bound on sampled trajectory plus interpolated edges."""
    active=(t[:,None]>=start)&(t[:,None]<=end)
    widths=[]
    for phi in np.arange(DIRECTIONS)*np.pi/DIRECTIONS:
        a=hist[:,:,0]*np.cos(phi)+hist[:,:,1]*np.sin(phi)
        left=np.array([np.interp(start[i],t,a[:,i]) for i in range(len(start))])
        right=np.array([np.interp(end[i],t,a[:,i]) for i in range(len(end))])
        hi=np.maximum(np.maximum(np.max(np.where(active,a,-np.inf),axis=0),left),right)
        lo=np.minimum(np.minimum(np.min(np.where(active,a,np.inf),axis=0),left),right)
        widths.append(hi-lo)
    return np.max(widths,axis=0)/np.cos(np.pi/(2*DIRECTIONS))

def evaluate(dec,focal,duration,portrait,profile,scan_ms=0.,mode='window',dt=.1):
    if mode not in ('window','extended') or not 0<=scan_ms<=100 or not 1<=duration<=120:raise ValueError('unsupported setting')
    v=PROFILES[profile];scan=scan_ms/1000
    p,c,corner=grid(focal,portrait,17);pc=p[c];points=np.concatenate((pc,p[corner]));n=len(pc)
    t=np.linspace(0,duration,round(duration/dt)+1)
    # Include short pre/post windows with sub-ms spacing; center row is reference.
    if scan:
        t=np.unique(np.r_[np.linspace(-scan/2,scan/2,61),t,np.linspace(duration-scan/2,duration+scan/2,61)])
    true=motion(points,t,dec,focal,portrait)
    pred_dec=float(np.clip(dec+v['dec_error'],-90,90));pf=focal*(1+v['focal_error'])
    tr,a=pose(pc,motion(pc,t,pred_dec,pf,portrait,v['roll_error']))
    ideal=image(points,tr,a)
    td=t-v['delay']+v['clock_rate']*t+v['jitter']*np.sin(2*np.pi*.7*t)
    if mode=='window':td=np.clip(td,0,duration)
    trd,ad=pose(pc,motion(pc,td,pred_dec,pf,portrait,v['roll_error']))
    timed=image(points,trd,ad)
    radius=np.max(np.linalg.norm(pc,axis=1))
    er=t[:,None]/duration*v['drift']*np.array([1.,-.5,.75])
    er+=v['osc']*np.sin(2*np.pi*.7*t[:,None]+np.array([0.,.7,1.3]))*np.array([1.,.5,1.])
    actual=image(points,trd+er[:,:2],ad+er[:,2]/radius)
    comp=[true-ideal,ideal-timed,timed-actual];direct=true-actual
    _,h,_=geometry(focal,portrait)
    # Under the hypothetical compensation the effective point location is original + residual.
    # Clip at borders: this is a row-coordinate schedule for sampled field, not proof of FOV retention.
    y=points[None,:,1]+direct[:,:,1]
    frac=np.clip((y+(h-1)/2)/(h-1),0,1)-.5
    begin=window_bounds(t,t[:,None]-scan*frac)
    end=window_bounds(t,t[:,None]-duration-scan*frac)
    if np.any(end<=begin):raise ValueError('invalid effective window')
    b=[masked_support(x,t,begin,end) for x in comp]
    actual_bound=masked_support(direct,t,begin,end)
    sum_bound=np.sum(b,axis=0)
    if np.any(actual_bound>sum_bound+1e-7):raise AssertionError('sample triangle bound violated')
    maxes=np.array([max(x[:n]) for x in b])
    tr_mm=trd*PIXEL_UM/1000
    return dict(focal_mm=focal,dec_deg=dec,seconds=duration,portrait=portrait,profile=profile,scan_ms=scan_ms,mode=mode,
        model_px=float(maxes[0]),timing_px=float(maxes[1]),execution_px=float(maxes[2]),sum_px=float(max(sum_bound[:n])),
        direct_center_max_px=float(max(actual_bound[:n])),center_p90_px=float(np.percentile(actual_bound[:n],90)),
        corner_max_px=float(max(actual_bound[n:])),demand_radial_mm=float(np.max(np.linalg.norm(tr_mm,axis=1))),
        demand_roll_deg=float(np.max(abs(np.degrees(ad)))),effective_duration_max_deviation_ms=float(max(abs(end-begin-duration))*1000),
        effective_midpoint_offset_ms=float(max(abs((end+begin-duration)/2))*1000),
        strict_pass=bool(np.all(maxes<=BUDGET) and max(sum_bound[:n])<=1),hardware_range_status='unknown',actual_camera_verified=False)

def batch_case(args):
    f,d,t=args
    return [evaluate(d,f,t,False,'low',s,m) for s,m in ((0,'window'),(30,'window'),(30,'extended'))]

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path('results/M2-21.json'));a=p.parse_args()
    # Sample three scan/control hypotheses, low error profile, fixed landscape geometry.
    focals=(14,20,24,35,50,85,100,135,200,300,400,500);decs=(0,15,30,60,75,90);durations=(5,10,15,30,60,120)
    cases=list(itertools.product(focals,decs,durations));rows=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        for args,out in zip(cases,pool.map(batch_case,cases)):
            rows.extend(out);print(*args,flush=True)
    columns=list(rows[0])
    for f in focals:
        path=a.output.with_name(a.output.stem+'-'+str(f)+a.output.suffix)
        path.write_text(json.dumps(dict(columns=columns,rows=[[r[k] for k in columns] for r in rows if r['focal_mm']==f]),separators=(',',':'),allow_nan=False)+'\n')
if __name__=='__main__':main()
