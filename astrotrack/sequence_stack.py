"""Offline mixed-exposure sequence: measured frame ledger and calibrated rate stack.
Clear-sky assumption; no camera control or modeled cloud layer.
"""
import hashlib,re,warnings
import numpy as np
from .time_bridge import ns
from .stacking import stars,register,warp,trail_proxy

def validate_ledger(records,images):
    if len(records)!=len(images) or not records:raise ValueError('ledger/image mismatch')
    seen=set();sid=records[0].get('session_id');last=None;dur=[];bounds=[]
    if not sid:raise ValueError('session absent')
    shape=np.asarray(images[0]).shape
    if len(shape)!=2:raise ValueError('2D image required')
    for r,im in zip(records,images):
        im=np.asarray(im)
        if im.shape!=shape or not np.isfinite(im).all():raise ValueError('invalid frame')
        d=r.get('frame_sha256')
        if not isinstance(d,str) or not re.fullmatch('[0-9a-f]{64}',d) or d in seen:raise ValueError('duplicate or invalid digest')
        actual=hashlib.sha256(np.asarray(im,dtype='<f4').tobytes()).hexdigest()
        if actual!=d:raise ValueError('digest mismatch')
        seen.add(d)
        if r.get('session_id')!=sid:raise ValueError('session mismatch')
        if r.get('time_source') not in ('synthetic_independent','external_calibrated_witness') or r.get('independently_bounded') is not True:
            raise ValueError('unbounded exposure')
        if r.get('linear_calibrated') is not True or r.get('fixed_gain') is not True:raise ValueError('unverified linear units')
        s,e,su,eu=map(ns,(r['start_ns'],r['end_ns'],r['start_radius_ns'],r['end_radius_ns']))
        if s<su or e-s<=su+eu:raise ValueError('invalid exposure interval')
        if last is not None and s-su<last:raise ValueError('overlap or unordered exposure')
        last=e+eu
        dur.append((e-s)/1e9);bounds.append(((e-s-su-eu)/1e9,(e-s+su+eu)/1e9))
    return np.asarray(dur),np.asarray(bounds)

def weighted_rate_stack(rates,variance_rates,durations,bounds):
    """Per-pixel inverse variance weighted linear rate; conditional on each
    supplied calibrated noise estimate. Interpolation covariance not certified."""
    a=np.asarray(rates,float);v=np.asarray(variance_rates,float);d=np.asarray(durations,float);b=np.asarray(bounds,float)
    if a.ndim!=3 or v.shape!=a.shape or len(a)<3 or d.shape!=(len(a),) or b.shape!=(len(a),2):raise ValueError('invalid stack arrays')
    if not np.isfinite(d).all() or not np.isfinite(b).all() or np.any(d<=0) or np.any(b[:,0]<=0) or np.any(b[:,0]>d) or np.any(b[:,1]<d):raise ValueError('invalid duration bounds')
    valid=np.isfinite(a)&np.isfinite(v)&(v>0)
    if np.isinf(a).any() or np.isinf(v).any():raise ValueError('invalid rate')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        med=np.nanmedian(np.where(valid,a,np.nan),axis=0)
        medvar=np.nanmedian(np.where(valid,v,np.nan),axis=0)
    n0=valid.sum(axis=0)
    # Under small sample sizes avoid falsely claiming outlier rejection.
    valid&=(np.abs(a-med)<=6*np.sqrt(v+medvar))|(n0<5)
    w=np.divide(1.,v,out=np.zeros_like(v),where=valid)
    total=w.sum(axis=0);out=np.divide(np.sum(np.where(valid,a,0.)*w,axis=0),total,
                                   out=np.full(total.shape,np.nan),where=total>0)
    nominal=np.sum(valid*d[:,None,None],axis=0)
    lower=np.sum(valid*b[:,0,None,None],axis=0)
    upper=np.sum(valid*b[:,1,None,None],axis=0)
    return out,dict(count=valid.sum(axis=0),integration_s=nominal,integration_lower_s=lower,
                    integration_upper_s=upper,weight_sum=total)

def process_sequence(images,variance_counts,records,*,shape_references=None,reference_scope=None,research_baseline=False,max_shift_px=28.):
    dur,bounds=validate_ledger(records,images)
    if len(variance_counts)!=len(images):raise ValueError('variance/image mismatch')
    shape=images[0].shape
    if not np.isfinite(max_shift_px) or not 1<=max_shift_px<=.25*min(shape):raise ValueError('invalid registration search radius')
    ref=stars(images[0])
    if len(ref)<12 or np.median(ref[:,2])>4 or np.median(ref[:,3])>1.35:raise ValueError('reference shape gate')
    profiles={float(dur[0]):ref}
    if shape_references is not None:
        if reference_scope not in ('synthetic_independent','external_calibrated_psf'):raise ValueError('uncertified shape reference')
        for t,refs in shape_references.items():
            if not refs:raise ValueError('empty shape references')
            if any(np.asarray(q).shape!=shape for q in refs):raise ValueError('reference shape mismatch')
            ss=[stars(q) for q in refs]
            if any(len(v)<12 or np.median(v[:,2])>4 or np.median(v[:,3])>1.35 for v in ss):raise ValueError('bad calibrated shape reference')
            profiles[float(t)]=np.concatenate(ss,axis=0)
    aligned=[];vars_=[];indices=[];rows=[]
    for i,(im,var) in enumerate(zip(images,variance_counts)):
        var=np.asarray(var,float)
        if var.shape!=shape or not np.isfinite(var).all() or np.any(var<=0):raise ValueError('invalid variance')
        s=stars(im);row=dict(index=i,duration_s=float(dur[i]),duration_lower_s=float(bounds[i,0]),duration_upper_s=float(bounds[i,1]),detected=len(s))
        if len(s)<max(12,.35*len(ref)):
            rows.append(dict(row,status='insufficient_stars'));continue
        pr=profiles.get(float(dur[i]))
        if pr is None and not research_baseline:
            rows.append(dict(row,status='missing_exposure_matched_psf'));continue
        pr=ref if pr is None else pr
        w0=np.median(pr[:,2]);e0=np.median(pr[:,3])
        width=float(np.median(s[:,2]));elong=float(np.median(s[:,3]));proxy=trail_proxy(s,pr)
        row.update(fwhm_proxy_px=width,elongation_proxy=elong,trail_proxy_px=proxy)
        if width>1.35*w0 or elong>max(1.35,1.25*e0) or proxy>1.:
            rows.append(dict(row,status='blur_or_trail_reject'));continue
        rr=register(s[:,:2],ref[:,:2],shape,max_shift=max_shift_px);row.update(rr);rows.append(row)
        if rr['status']=='registered':
            aligned.append(warp((im-np.median(im))/dur[i],rr))
            # Warp variance linearly as conservative marginal proxy under
            # bilinear interpolation with nonnegative weights. Covariance
            # across adjacent output pixels is not independently certified.
            vars_.append(warp(var/dur[i]**2,rr));indices.append(i)
    if len(indices)<3:raise ValueError('insufficient accepted exposures')
    out,maps=weighted_rate_stack(aligned,vars_,dur[indices],bounds[indices])
    total=float(sum(dur[indices]));low=float(sum(bounds[indices,0]))
    start=ns(records[0]['start_ns']);end=ns(records[-1]['end_ns'])
    wall=(end-start)/1e9
    if max(maps['integration_s'].ravel())>total+1e-8:raise AssertionError('impossible integration')
    return out,maps,dict(total_frames=len(images),accepted=len(indices),accepted_seconds=total,
      accepted_lower_s=low,attempted_seconds=float(sum(dur)),wall_s=wall,coverage_fraction_90=float(np.mean(maps['integration_s']>=.9*total)),
      integration_center_s=float(maps['integration_s'][shape[0]//2,shape[1]//2]),
      actual_camera_verified=False,rows=rows)
