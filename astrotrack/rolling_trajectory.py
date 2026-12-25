"""Continuous point-source trajectory through row-dependent exposure windows.

Pinhole model, fixed tripod or ideal center translation, not camera hardware.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
from .model import OMEGA,geometry,basis,spherical_oracle

def rotation(roll):
    a=np.radians(roll);return np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])

def positions(points,t,dec,focal,roll,compensation='fixed'):
    p=np.asarray(points,float);t=np.broadcast_to(np.asarray(t,float),(len(p),))
    if p.ndim!=2 or p.shape[1]!=2 or not np.isfinite(p).all() or not np.isfinite(t).all():raise ValueError('invalid trajectory inputs')
    _,_,f=geometry(focal);r2=rotation(roll);b=basis(dec)
    def project(q):
        rays=np.column_stack(((q@r2.T)/f,np.ones(len(q))))@b.T
        a=-OMEGA*t;c=np.cos(a);s=np.sin(a)
        v=np.column_stack((c*rays[:,0]-s*rays[:,1],s*rays[:,0]+c*rays[:,1],rays[:,2]))@b
        if np.any(v[:,2]<=0):raise ValueError('nonforward projection')
        return (f*v[:,:2]/v[:,2,None])@r2
    v=project(p)
    if compensation=='center_translation':v-=project(np.zeros_like(p))
    elif compensation!='fixed':raise ValueError('invalid compensation')
    return v

def position_oracle(p,t,dec,focal,roll,compensation):
    r=rotation(roll);q=spherical_oracle(np.asarray(p).reshape(1,2)@r.T,t,dec,focal)[0]@r
    if compensation=='center_translation':q-=spherical_oracle([[0,0]],t,dec,focal)[0]@r
    return q

def row_fraction(p,h):
    return np.clip((p[:,1]+(h-1)/2)/(h-1),0,1)

def edge_roots(points,dec,focal,roll,duration,scan_start,scan_end,compensation):
    """Solve t=base+scan*row_fraction(position(t)) by bounded vector bisection.

    Clipping is only numeric bracket construction; rays at evaluated boundaries
    must remain inside the modeled image for the case to be retained.
    """
    if not all(math.isfinite(x) for x in (duration,scan_start,scan_end)) or duration<=0 or not 0<=scan_start<=.1 or not 0<=scan_end<=.1:raise ValueError('unsupported shutter schedule')
    w,h,_=geometry(focal)
    def root(base,scan):
        lo=np.full(len(points),base);hi=np.full(len(points),base+scan)
        for _ in range(45):
            mid=(lo+hi)/2
            v=positions(points,mid,dec,focal,roll,compensation)
            f=mid-base-scan*row_fraction(v,h)
            lo=np.where(f<0,mid,lo);hi=np.where(f>=0,mid,hi)
        return (lo+hi)/2
    a,b=root(0.,scan_start),root(duration,scan_end)
    if np.any(b<=a):raise ValueError('ambiguous exposure interval')
    for t in (a,(a+b)/2,b):
        p=positions(points,t,dec,focal,roll,compensation)
        if np.any(np.abs(p[:,0])>(w-1)/2) or np.any(np.abs(p[:,1])>(h-1)/2):raise ValueError('star outside modeled frame')
    return a,b

def centroid(points,a,b,dec,focal,roll,compensation,order=16):
    x,w=np.polynomial.legendre.leggauss(order);out=np.zeros_like(points,dtype=float)
    for node,weight in zip(x,w):
        t=(a+b)/2+node*(b-a)/2
        out+=weight*positions(points,t,dec,focal,roll,compensation)/2
    return out

def run_case(focal,dec,roll,duration,scan_ms,mode,compensation):
    from scipy.optimize import brentq
    w,h,_=geometry(focal)
    x,y=np.meshgrid(np.linspace(-.32*w,.32*w,5),np.linspace(-.32*h,.32*h,5))
    p=np.column_stack((x.ravel(),y.ravel()))
    ss=scan_ms/1000.;se=ss if mode=='shared' else ss/2
    a,b=edge_roots(p,dec,focal,roll,duration,ss,se,compensation)
    frac=row_fraction(p,h);af=ss*frac;bf=duration+se*frac
    c=centroid(p,a,b,dec,focal,roll,compensation,32)
    cg=centroid(p,np.zeros(len(p)),np.full(len(p),duration),dec,focal,roll,compensation,32)
    cf=centroid(p,af,bf,dec,focal,roll,compensation,32)
    cc=centroid(p,np.full(len(p),ss/2),np.full(len(p),duration+se/2),dec,focal,roll,compensation,32)
    c16=centroid(p,a,b,dec,focal,roll,compensation,16)
    mid=(a+b)/2;mid_point=positions(p,mid,dec,focal,roll,compensation)
    # Independent scalar spherical oracle and Brent roots for a center and four corners.
    errors=[];pos_errors=[]
    for i in (0,4,12,20,24):
        for base,scan,expected in ((0.,ss,a[i]),(duration,se,b[i])):
            def f(t):
                q=position_oracle(p[i],t,dec,focal,roll,compensation)
                return t-base-scan*np.clip((q[1]+(h-1)/2)/(h-1),0,1)
            root=base if scan==0 else brentq(f,base,base+scan,xtol=1e-12)
            errors.append(abs(root-expected))
        pos_errors.append(np.linalg.norm(position_oracle(p[i],mid[i],dec,focal,roll,compensation)-mid_point[i]))
    trail=np.linalg.norm(positions(p,b,dec,focal,roll,compensation)-positions(p,a,dec,focal,roll,compensation),axis=1)
    return dict(focal_mm=focal,dec_deg=dec,roll_deg=roll,seconds=duration,scan_ms=scan_ms,mode=mode,compensation=compensation,
        points=len(p),max_duration_deviation_ms=float(np.max(abs(b-a-duration))*1000),
        max_midpoint_offset_ms=float(np.max(abs(mid-duration/2))*1000),
        max_center_aligned_midpoint_offset_ms=float(np.max(abs(mid-(duration+(ss+se)/2)/2))*1000),
        max_global_centroid_difference_px=float(np.linalg.norm(c-cg,axis=1).max()),
        max_center_aligned_centroid_difference_px=float(np.linalg.norm(c-cc,axis=1).max()),
        max_fixed_row_centroid_error_px=float(np.linalg.norm(c-cf,axis=1).max()),
        max_fixed_row_edge_error_ms=float(max(np.max(abs(a-af)),np.max(abs(b-bf)))*1000),
        max_midpoint_vs_centroid_px=float(np.linalg.norm(mid_point-c,axis=1).max()),
        max_endpoint_trail_px=float(trail.max()),max_quadrature_delta_px=float(np.linalg.norm(c-c16,axis=1).max()),
        max_oracle_edge_error_ns=float(max(errors)*1e9),max_oracle_position_error_px=float(max(pos_errors)),
        actual_camera_verified=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path('results/M2-20.json'));a=p.parse_args()
    cases=[x for x in itertools.product((24,100,500),(0,30,75),(0,90),(15,60),(0,10,30),('shared','differential'),('fixed','center_translation')) if x[4] or x[5]=='shared']
    rows=[]
    for args in cases:
        try:rows.append(dict(run_case(*args),status='evaluated'))
        except ValueError as e:
            rows.append(dict(zip(('focal_mm','dec_deg','roll_deg','seconds','scan_ms','mode','compensation'),args),status='unavailable',reason=str(e)))
    for f,mode in itertools.product((24,100,500),('fixed','center_translation')):
        path=a.output.with_name(a.output.stem+'-'+str(f)+'-'+mode+a.output.suffix)
        path.write_text('{"rows":[\n'+',\n'.join(json.dumps(r,allow_nan=False,separators=(',',':')) for r in rows if r['focal_mm']==f and r['compensation']==mode)+'\n]}\n')
if __name__=='__main__':main()
