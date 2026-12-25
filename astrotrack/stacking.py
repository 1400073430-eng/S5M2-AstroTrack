"""Offline equal-exposure linear grayscale stellar stack prototype.
No camera access; rejects unqualified frames before registration/stacking.
"""
import warnings
import numpy as np
from scipy.ndimage import maximum_filter,gaussian_filter,affine_transform
from scipy.spatial import cKDTree
from .model import fit_rigid

def stars(image,max_stars=100):
    a=np.asarray(image,float)
    if a.ndim!=2 or min(a.shape)<32 or not np.isfinite(a).all():raise ValueError('finite 2D image required')
    med=float(np.median(a));noise=max(1.,1.4826*np.median(abs(a-med)))
    sm=gaussian_filter(a,.8)
    yy,xx=np.nonzero((sm==maximum_filter(sm,9))&(sm>med+6*noise))
    order=np.argsort(sm[yy,xx])[::-1];out=[]
    for i in order:
        x,y=xx[i],yy[i]
        if x<6 or y<6 or x>=a.shape[1]-6 or y>=a.shape[0]-6:continue
        patch=a[y-5:y+6,x-5:x+6]
        edge=np.r_[patch[0],patch[-1],patch[1:-1,0],patch[1:-1,-1]]
        w=np.maximum(patch-np.median(edge)-noise,0.)
        if w.sum()<25*noise:continue
        Y,X=np.indices(w.shape);X=X-5;Y=Y-5
        cx=(X*w).sum()/w.sum();cy=(Y*w).sum()/w.sum()
        v=np.stack((X-cx,Y-cy),axis=-1)
        cov=np.einsum('ij,ijk,ijl->kl',w,v,v)/w.sum()
        eig=np.linalg.eigvalsh(cov)
        if eig[0]<.25 or eig[1]>20:continue
        out.append([x+cx,y+cy,2.355*np.sqrt((eig[0]+eig[1])/2),np.sqrt(eig[1]/eig[0]),w.sum()])
        if len(out)>=max_stars:break
    return np.asarray(out,float).reshape(-1,5)

def rot(a):
    return np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])

def pairs(p,q,tr,a,limit):
    z=p@rot(a).T+tr
    dist,j=cKDTree(q).query(z)
    _,inv=cKDTree(z).query(q)
    i=np.arange(len(z));ok=(dist<=limit)&(inv[j]==i)
    return i[ok],j[ok]

def register(src,ref,shape,max_shift=28.,max_rot_deg=3.,scale_screen=True):
    # Detection coordinates are x,y. Work about common image center.
    p=np.asarray(src,float);q=np.asarray(ref,float)
    if p.ndim!=2 or q.ndim!=2 or p.shape[1]!=2 or q.shape[1]!=2 or not np.isfinite(p).all() or not np.isfinite(q).all():raise ValueError('invalid detections')
    if len(p)<12 or len(q)<12:return dict(status='insufficient_stars')
    c=np.array([(shape[1]-1)/2,(shape[0]-1)/2]);p=p-c;q=q-c
    best=None;binwidth=2.5
    for a in np.radians(np.arange(-max_rot_deg,max_rot_deg+.01,.5)):
        z=p[:45]@rot(a).T
        delta=(q[:45][None,:,:]-z[:,None,:]).reshape(-1,2)
        delta=delta[np.max(abs(delta),axis=1)<=max_shift]
        if not len(delta):continue
        bins=np.round(delta/binwidth).astype(int)
        cells,counts=np.unique(bins,axis=0,return_counts=True)
        for cell in cells[np.argsort(counts)[-3:]]:
            tr=cell*binwidth;i,j=pairs(p,q,tr,a,3.2)
            if len(i)<12:continue
            tr2,a2,_=fit_rigid(p[i],q[j])
            i,j=pairs(p,q,tr2,a2,1.5)
            if len(i)<12:continue
            err=np.linalg.norm(p[i]@rot(a2).T+tr2-q[j],axis=1)
            score=(len(i),-float(np.median(err)))
            if best is None or score>best[0]:best=(score,tr2,a2)
    if best is None:return dict(status='no_match')
    _,tr,a=best;i,j=pairs(p,q,tr,a,1.5)
    # Hold out alternating matched points after spatial ordering; fit once
    # to training points, test the held-out residual and spatial extent.
    idx=np.argsort(p[i,0]+.371*p[i,1]);train=idx[::2];test=idx[1::2]
    tr,a,_=fit_rigid(p[i[train]],q[j[train]])
    pc=p[i[train]]-p[i[train]].mean(axis=0);qc=q[j[train]]-q[j[train]].mean(axis=0)
    scale=float(np.sum((pc@rot(a).T)*qc)/np.sum(pc*pc))
    if scale_screen and abs(scale-1.)>.0015:
        return dict(status='nonrigid_scale_reject',matches=len(i),estimated_scale=scale)
    err=np.linalg.norm(p[i[test]]@rot(a).T+tr-q[j[test]],axis=1)
    span=np.ptp(q[j[test]],axis=0)
    if max(abs(tr))>max_shift+1 or abs(np.degrees(a))>max_rot_deg+.25 or len(test)<6 or min(span)<.25*min(shape) or np.percentile(err,90)>.65:
        return dict(status='registration_gate_reject',matches=len(i),holdout_p90_px=float(np.percentile(err,90)))
    # Final estimate keeps all mutually matched points only after gate.
    tr,a,_=fit_rigid(p[i],q[j])
    return dict(status='registered',translation_xy=tr.tolist(),rotation_rad=float(a),matches=len(i),
         holdout_p90_px=float(np.percentile(err,90)),center_xy=c.tolist(),estimated_scale=scale)

def warp(image,registration):
    a=registration['rotation_rad'];t=np.array(registration['translation_xy']);c=np.array(registration['center_xy'])
    inv=rot(-a);offset=c-inv@(c+t)
    # scipy uses y,x; convert inverse map from x,y.
    flip=np.array([[0,1],[1,0]])
    return affine_transform(np.asarray(image,float),flip@inv@flip,offset=flip@offset,order=1,mode='constant',cval=np.nan,prefilter=False)

def robust_stack(frames):
    if len(frames)<3:raise ValueError('need at least 3 registered frames')
    a=np.asarray(frames,float)
    if a.ndim!=3 or np.isinf(a).any():raise ValueError('invalid stack')
    # Equal subexposures only. Median sky offset is removed by caller.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        med=np.nanmedian(a,axis=0);mad=1.4826*np.nanmedian(abs(a-med),axis=0)
        valid=np.isfinite(a)
        count=np.sum(valid,axis=0)
        # Robust clipping floor avoids collapse when small sample MAD=0.
        valid&=(abs(a-med)<=np.maximum(4.5*mad,3.))| (count<5)
    n=valid.sum(axis=0)
    out=np.divide(np.sum(np.where(valid,a,0.),axis=0),n,out=np.full(n.shape,np.nan),where=n>0)
    return out,n

def trail_proxy(stars,reference):
    def anis(x):return float(np.median(2*(x[:,2]/2.355)**2*(x[:,3]**2-1)/(x[:,3]**2+1)))
    return float(np.sqrt(12*max(0.,anis(stars)-anis(reference))))

def process(images,*,strict_quality=True):
    if len(images)<3:raise ValueError('need reference and >=2 additional frames')
    shape=images[0].shape
    if any(x.shape!=shape for x in images):raise ValueError('mixed shape')
    ref=stars(images[0])
    if len(ref)<12:raise ValueError('reference insufficient stars')
    w0=np.median(ref[:,2]);e0=np.median(ref[:,3])
    if w0>4. or e0>1.35:raise ValueError('reference shape gate rejected')
    aligned=[];rows=[]
    for k,im in enumerate(images):
        s=stars(im);row=dict(index=k,detected=len(s))
        if len(s)<max(12,.35*len(ref)):
            rows.append(dict(row,status='insufficient_stars'));continue
        width=float(np.median(s[:,2]));elong=float(np.median(s[:,3]))
        row.update(fwhm_proxy_px=width,elongation_proxy=elong,trail_proxy_px=trail_proxy(s,ref))
        if width>1.35*w0 or elong>max(1.35,1.25*e0):
            rows.append(dict(row,status='blur_gate_reject'));continue
        if strict_quality and row['trail_proxy_px']>1.:
            rows.append(dict(row,status='trail_gate_reject'));continue
        r=register(s[:,:2],ref[:,:2],shape,scale_screen=strict_quality)
        row.update(r);rows.append(row)
        if r['status']=='registered':
            aligned.append(warp(im-np.median(im),r))
    im,n=robust_stack(aligned)
    return im,n,rows
