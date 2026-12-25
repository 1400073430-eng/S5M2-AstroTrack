"""Generic image-stabilization demand simulation, NOT S5M2 mechanism parameters.
Image-domain abstract first-order response; no device communication.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.signal import lfilter
from .model import OMEGA,PIXEL_UM,geometry,project_motion,fit_rigid
from .optimize import grid,apply

DURATION=60.
MODES=("hold","linear","continuous")
PERIODS=(10,100,500)
DELAYS=(0,50,200)
TAUS=(10,100)

def reference(t,focal=24.):
    _,_,f=geometry(focal)
    return f*np.tan(OMEGA*np.asarray(t))

def response(u,dt,tau):
    if tau<=0:raise ValueError("positive time constant required")
    a=np.exp(-dt/tau)
    # Exact response to zero-order input over one integration interval:
    # y[n] depends on u[n-1] and y[n-1], initial y[0] = 0.
    return lfilter([0.,1.-a],[1.,-a],u)

def simulate(mode,period_ms,delay_ms,tau_ms,dt_ms=1.,focal=24.,duration=DURATION):
    if mode not in (*MODES,"half_pixel"):raise ValueError(mode)
    n=int(round(duration*1000/dt_ms))
    t=np.arange(n+1)*dt_ms/1000
    period_steps=int(round(period_ms/dt_ms));delay_steps=int(round(delay_ms/dt_ms))
    if period_steps<=0:raise ValueError("invalid period")
    td=np.maximum(0,np.arange(n+1)-delay_steps)
    if mode=="hold":
        sample_indices=(td//period_steps)*period_steps
        target=reference(sample_indices*dt_ms/1000,focal)
    elif mode=="linear":
        left=(td//period_steps)*period_steps;right=left+period_steps
        a=(td-left)/period_steps
        target=(1-a)*reference(left*dt_ms/1000,focal)+a*reference(right*dt_ms/1000,focal)
    elif mode=="continuous":
        target=reference(td*dt_ms/1000,focal)
    else:
        target=np.floor(reference(td*dt_ms/1000,focal)/.5)*.5
    actual=response(target,dt_ms/1000,tau_ms/1000)
    ideal=reference(t,focal)
    r=ideal-actual
    return {"mode":mode,"period_ms":period_ms,"delay_ms":delay_ms,"tau_ms":tau_ms,"dt_ms":dt_ms,
            "duration_s":duration,"focal_mm":focal,"diameter_px":float(np.ptp(r)),
            "end_error_px":float(r[-1]),"rms_px":float(np.sqrt(np.mean(r*r))),
            "max_abs_px":float(np.max(abs(r))),"ideal_end_um":float(ideal[-1]*PIXEL_UM),
            "within_execution_budget":bool(np.ptp(r)<=.35)}

def envelope(dec,focal,duration,portrait):
    # Required image-plane transform in centered coordinate system. No
    # physical mechanical clearance or feedback is inferred.
    p,center,corners=grid(focal,portrait,17)
    rows=[]
    for t in np.arange(duration+1.):
        q=project_motion(p,t,dec,focal,portrait)
        trans,angle,_=fit_rigid(p[center],q[center])
        rows.append((trans[0],trans[1],angle))
    z=np.array(rows);offset=(z.max(axis=0)+z.min(axis=0))/2
    pre=z-offset
    def peak_corner(zv):
        return max(float(np.linalg.norm(apply(p[corners],v[:2],v[2])-p[corners],axis=1).max()) for v in zv)
    return {"dec":dec,"focal":focal,"duration":duration,"portrait":portrait,
            "x_peak_centered_um":float(abs(z[:,0]).max()*PIXEL_UM),
            "y_peak_centered_um":float(abs(z[:,1]).max()*PIXEL_UM),
            "roll_peak_centered_deg":float(np.degrees(abs(z[:,2]).max())),
            "x_peak_midpoint_um":float(abs(pre[:,0]).max()*PIXEL_UM),
            "y_peak_midpoint_um":float(abs(pre[:,1]).max()*PIXEL_UM),
            "roll_peak_midpoint_deg":float(np.degrees(abs(pre[:,2]).max())),
            "corner_peak_centered_um":peak_corner(z)*PIXEL_UM,
            "corner_peak_midpoint_um":peak_corner(pre)*PIXEL_UM}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=Path("results/IBIS-SIM-01.json"))
    a=ap.parse_args()
    cases=list(itertools.product(MODES,PERIODS,DELAYS,TAUS))
    base=[simulate(*c) for c in cases]
    fine=[simulate(*c,dt_ms=.5) for c in cases]
    half=[simulate("half_pixel",10,d,t,dt_ms=.5) for d,t in itertools.product(DELAYS,TAUS)]
    env=[envelope(*c) for c in itertools.product((0,45,75),(20,24),(60,120),(False,True))]
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps({"base":base,"half_step":fine,"half_pixel":half,"envelope":env},indent=2,allow_nan=False)+"\n")
    print(f"{len(base)} cases; {len(fine)} half-step checks; {len(half)} half-pixel; {len(env)} image envelope cases")
if __name__=="__main__":main()
