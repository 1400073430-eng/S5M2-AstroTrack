"""Candidate screening without the generator's truth coordinates.

A quality screen, not an independent position or optical-calibration certificate.
"""
import numpy as np
from scipy.spatial import cKDTree
from .blind_solve import solve_local,refine_pinhole,detect
from .multiscale_detection import detect_multiscale

def associate(wcs,coords,stars,cutoff=3.):
    p=np.column_stack(wcs.world_to_pixel(coords))
    valid=np.flatnonzero(np.isfinite(p).all(axis=1))
    if not len(valid) or not len(stars):return np.empty(0,int),np.empty(0,int),np.empty(0)
    dist,idx=cKDTree(stars).query(p[valid]);seen=set();a=[];b=[];e=[]
    for i in np.argsort(dist):
        if dist[i]>cutoff or idx[i] in seen:continue
        a.append(valid[i]);b.append(idx[i]);e.append(dist[i]);seen.add(idx[i])
    return np.array(a,int),np.array(b,int),np.array(e,float)

def coverage(xy,width=1200,height=800):
    if not len(xy):return 0.,0
    return float(np.ptp(xy[:,0])/width*np.ptp(xy[:,1])/height),len(set((int(x>=width/2),int(y>=height/2)) for x,y in xy))

def assess(solver,stars,focal,width=1200,height=800):
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    m,status=solve_local(solver,stars,focal,width)
    rec=dict(detected=len(stars),status=status,eligible=False,logodds=None,matched=0,train=0,held=0,held_p90_px=None,coverage=None,quadrants=0)
    if m is None:return rec,None
    rec['logodds']=float(m.logodds)
    coords=SkyCoord([x.ra_deg for x in m.stars]*u.deg,[x.dec_deg for x in m.stars]*u.deg,frame='fk5',equinox='J2000')
    old=m.astropy_wcs()
    a,b,e=associate(old,coords,stars,4.)
    rec['matched']=len(a)
    if len(a)<15 or rec['logodds']<100:return rec,None
    # Deterministic spatially distributed split; held-out points never enter the fit.
    order=np.argsort(stars[b,0])
    test=order[::3];train=np.delete(order,np.arange(0,len(order),3))
    rec['train']=len(train);rec['held']=len(test)
    span,nq=coverage(stars[b],width,height);rec.update(coverage=span,quadrants=nq)
    if len(train)<10 or len(test)<5 or span<.12 or nq<3:return rec,None
    wt,nt=refine_pinhole(m,stars[b[train]],width,height)
    if nt<10:return rec,None
    pred=np.column_stack(wt.world_to_pixel(coords[a[test]]))
    errs=np.linalg.norm(pred-stars[b[test]],axis=1)
    if not np.isfinite(errs).all():return rec,None
    rec['held_p90_px']=float(np.percentile(errs,90))
    if rec['held_p90_px']>1.5:return rec,None
    w,n=refine_pinhole(m,stars,width,height)
    if n<10:return rec,None
    rec.update(eligible=True,status='screened_candidate',refined=n)
    return rec,w

def grid_agreement(w1,w2,width=1200,height=800):
    """Symmetric WCS comparison at nine image positions, in pixels."""
    x,y=np.meshgrid([.1*(width-1),.5*(width-1),.9*(width-1)],[.1*(height-1),.5*(height-1),.9*(height-1)])
    p=np.column_stack((x.ravel(),y.ravel()))
    errs=[]
    for a,b in ((w1,w2),(w2,w1)):
        sky=a.pixel_to_world(p[:,0],p[:,1])
        q=np.column_stack(b.world_to_pixel(sky))
        if not np.isfinite(q).all():return float('inf')
        errs.extend(np.linalg.norm(q-p,axis=1))
    return float(max(errs))

def choose(b,m,wb,wm,width=1200,height=800):
    """Prefer eligible baseline; both eligible but conflicting means reject."""
    if b['eligible'] and m['eligible']:
        diff=grid_agreement(wb,wm,width,height)
        if diff>1.5:return 'conflict',None,diff if np.isfinite(diff) else None
        return 'dual_baseline',wb,diff
    if b['eligible']:return 'single_baseline',wb,None
    if m['eligible']:return 'single_multiscale',wm,None
    return 'no_eligible',None,None

def solve_image(solver,img,focal):
    h,w=img.shape;b,wb=assess(solver,detect(img),focal,w,h)
    m,wm=assess(solver,detect_multiscale(img),focal,w,h)
    kind,wc,diff=choose(b,m,wb,wm,w,h)
    return dict(route=kind,grid_max_px=diff,baseline=b,multiscale=m,certificate=None),wc
