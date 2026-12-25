"""Offline comparison of geometric compensation objectives.

The fitting coefficients are in the image plane only, not camera commands.
"""
import argparse, itertools, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from .model import geometry, project_motion, fit_rigid

def grid(focal, portrait, n=17):
    w,h,_=geometry(focal,portrait)
    xx,yy=np.meshgrid(np.linspace(-w/2,w/2,n),np.linspace(-h/2,h/2,n))
    p=np.column_stack((xx.ravel(),yy.ravel()))
    center=(abs(p[:,0])<=w/4)&(abs(p[:,1])<=h/4)
    corners=(abs(p[:,0])==w/2)&(abs(p[:,1])==h/2)
    return p,center,corners

def weighted_fit(p,q,w):
    w=np.asarray(w,float); w=w/w.sum()
    pc=w@p; qc=w@q
    u,_,vt=np.linalg.svd(((p-pc)*w[:,None]).T@(q-qc))
    d=np.eye(2);d[1,1]=np.linalg.det(vt.T@u.T)
    r=vt.T@d@u.T
    tr=qc-r@pc
    return tr,math.atan2(r[1,0],r[0,0])

def approx_minimax(p,q,dirs=32):
    # Minimize polygonal directional support of small-angle residual.
    # Exact rotation and full sampled history are evaluated separately.
    scale=max(np.linalg.norm(p,axis=1))
    j=np.column_stack((-p[:,1],p[:,0]))/scale
    ang=np.arange(dirs)*2*np.pi/dirs
    n=np.column_stack((np.cos(ang),np.sin(ang)))
    m=np.einsum("nd,kd->nk",j,n)
    b=(q-p)@n.T
    shape=m.shape
    mat=np.stack((-np.broadcast_to(n[:,0],shape),
                  -np.broadcast_to(n[:,1],shape),-m,-np.ones(shape)),axis=-1)
    result=linprog([0,0,0,1],A_ub=mat.reshape(-1,4),b_ub=(-b).ravel(),
                  bounds=[(None,None)]*3+[(0,None)],method="highs")
    if not result.success: raise RuntimeError(result.message)
    return result.x[:2],result.x[2]/scale

def apply(p,tr,theta):
    r=np.array([[math.cos(theta),-math.sin(theta)],[math.sin(theta),math.cos(theta)]])
    return p@r.T+tr

def diameters(history):
    # True maximum pairwise distance among sampled times, independent of
    # the direction or monotonicity of the residual motion.
    d=np.zeros(history.shape[1])
    for i,a in enumerate(history):
        d=np.maximum(d,np.linalg.norm(history[i:]-a,axis=2).max(axis=0))
    return d

def endpoint_pair_bound(p,q):
    # For any rigid transform, distance between every pair is preserved.
    # Triangle inequality gives max point error >= half the worst
    # difference in pair separation. Valid for endpoint residual variation
    # when the starting compensation exactly matches the initial scene.
    a=np.linalg.norm(p[:,None]-p[None,:],axis=2)
    b=np.linalg.norm(q[:,None]-q[None,:],axis=2)
    return float(np.max(abs(a-b))/2)

def evaluate(dec,focal,duration,portrait,step=1.,n=17):
    p,center,corners=grid(focal,portrait,n)
    times=np.linspace(0,duration,int(round(duration/step))+1)
    q=np.array([project_motion(p,t,dec,focal,portrait) for t in times])
    end=q[-1]
    tr_lp,a_lp=approx_minimax(p[center],end[center])
    objectives={"global":np.ones(len(p)),
                "weighted_4":np.where(center,4.,1.),
                "weighted_16":np.where(center,16.,1.),
                "center_only":center.astype(float)}
    ret={}
    for key in (*objectives,"center_minimax_linear"):
        hist=[]
        for t,frame in zip(times,q):
            if key=="center_minimax_linear":
                tr,a=tr_lp*t/duration,a_lp*t/duration
            else:
                tr,a=weighted_fit(p,frame,objectives[key])
            hist.append(frame-apply(p,tr,a))
        d=diameters(np.array(hist))
        ret[key]={"center_median":float(np.median(d[center])),
                  "center_p90":float(np.percentile(d[center],90)),
                  "center_max":float(max(d[center])),
                  "corners_max":float(max(d[corners])),
                  "full_rms":float(np.sqrt(np.mean(d*d)))}
        ret[key]["target_1px_2px"]=ret[key]["center_median"]<=1 and ret[key]["center_p90"]<=2
    return {"dec":dec,"focal":focal,"duration":duration,"portrait":portrait,
            "step":step,"n":n,"center_points":int(center.sum()),
            "endpoint_center_max_lower_bound":endpoint_pair_bound(p[center],end[center]),
            "metrics":ret}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/M1-02.json"))
    args=ap.parse_args()
    base=[evaluate(*args) for args in itertools.product((0,45,75),(20,24),(60,120),(False,True))]
    # Half-step convergence on both equatorial and near-pole reference, plus spatial refinement.
    refine=[evaluate(d,24,60,False,step=.5,n=17) for d in (0,75)]
    dense=[evaluate(d,24,60,False,step=.5,n=33) for d in (0,75)]
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps({"base":base,"half_step":refine,"dense":dense},indent=2,allow_nan=False)+"\n")
    print(f"{len(base)} baseline cases, {len(refine)} half-step, {len(dense)} denser grid")
if __name__=="__main__": main()
