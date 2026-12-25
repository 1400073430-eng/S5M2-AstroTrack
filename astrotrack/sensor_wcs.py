"""Exact coordinate lift for isotropic RAW bin/crop, with no optical-center claim."""
import numpy as np

def _pair(value,name,integer=False):
    x=np.asarray(value)
    if x.shape!=(2,) or not np.isfinite(x.astype(float)).all():raise ValueError('invalid '+name)
    if integer and (not np.equal(x,x.astype(int)).all()):raise ValueError('noninteger '+name)
    return x.astype(int if integer else float)

def validate_mapping(info):
    m=info['mapping'];wh=_pair(info['preview_wh'],'preview shape',True)
    full=_pair(m['raw_full_wh'],'full shape',True);vis=_pair(info['raw_visible_wh'],'visible shape',True)
    margin=_pair(m['raw_visible_origin_full_xy'],'visible origin',True);crop=_pair(m['raw_crop_wh'],'crop shape',True)
    origin=_pair(m['raw_xy_origin'],'visible bin origin')
    step=m['raw_xy_step']
    if type(step)!=int or step<=0 or step%2 or min(wh)<1:raise ValueError('invalid Bayer bin step')
    if m.get('axis_layout')!='raw_x_right_y_down' or m.get('orientation_applied') is not False:raise ValueError('rotation or layout not supported')
    if np.any(margin<0) or np.any(crop<=0) or np.any(crop>vis) or np.any(margin+vis>full) or np.any(crop!=wh*step):
        raise ValueError('inconsistent sensor bounds')
    if np.any(origin<0) or np.any(origin>=step):raise ValueError('out-of-bin origin')
    origin_full=_pair(m['raw_xy_origin_full'],'full bin origin')
    if not np.array_equal(origin_full,origin+margin):raise ValueError('full and visible origin disagree')
    return wh,full,origin_full,step

def preview_to_full(xy,info):
    _,_,origin,step=validate_mapping(info)
    a=np.asarray(xy,float)
    if a.shape[-1:]!=(2,) or not np.isfinite(a).all():raise ValueError('invalid XY')
    return a*step+origin

def full_to_preview(xy,info):
    _,_,origin,step=validate_mapping(info)
    a=np.asarray(xy,float)
    if a.shape[-1:]!=(2,) or not np.isfinite(a).all():raise ValueError('invalid XY')
    return (a-origin)/step

def lift_wcs(wcs,info):
    """Compose zero-based affine with TAN/TAN-SIP WCS; output full sensor WCS.

    Out-of-crop rays are mathematical extrapolation, not calibrated pixels.
    """
    from astropy.wcs import Sip
    wh,full,origin,step=validate_mapping(info)
    if wcs.pixel_n_dim!=2 or wcs.world_n_dim!=2 or not wcs.has_celestial:raise ValueError('2D celestial WCS required')
    if list(wcs.wcs.ctype) not in (['RA---TAN','DEC--TAN'],['RA---TAN-SIP','DEC--TAN-SIP']):raise ValueError('unsupported projection')
    if wcs.pixel_shape is not None and tuple(wh)!=tuple(wcs.pixel_shape):raise ValueError('preview WCS dimension mismatch')
    if any(getattr(wcs,k,None) is not None for k in ('cpdis1','cpdis2','det2im1','det2im2')):raise ValueError('unsupported lookup distortions')
    if not np.isfinite(wcs.pixel_scale_matrix).all() or abs(np.linalg.det(wcs.pixel_scale_matrix))<1e-20:raise ValueError('singular WCS')
    out=wcs.deepcopy()
    cp=origin+1+step*(wcs.wcs.crpix-1)
    out.wcs.crpix=cp
    if wcs.wcs.has_cd():out.wcs.cd=wcs.wcs.cd/step
    else:out.wcs.cdelt=wcs.wcs.cdelt/step
    if wcs.sip is not None:
        if not np.allclose(wcs.sip.crpix,wcs.wcs.crpix,rtol=0,atol=1e-8):raise ValueError('SIP reference mismatch')
        def coeff(a):
            if a is None:return None
            i,j=np.indices(a.shape)
            return a*float(step)**(1-i-j)
        out.sip=Sip(coeff(wcs.sip.a),coeff(wcs.sip.b),coeff(wcs.sip.ap),coeff(wcs.sip.bp),cp)
    out.pixel_shape=tuple(map(int,full))
    return out

def pose_input(wcs,info,center_full_xy,*,center_provenance,source_kind,site,clock_record,event):
    """Build candidate-only input to wcs_pose.adapt. No inferred center or UTC."""
    wh,full,origin,step=validate_mapping(info)
    if not isinstance(center_provenance,str) or not center_provenance.strip():raise ValueError('optical center provenance required')
    center=_pair(center_full_xy,'independently supplied optical center')
    for d in ((0,0),(32,0),(-32,0),(0,32),(0,-32)):
        p=full_to_preview(center+np.array(d),info)
        if np.any(p<0) or np.any(p>wh-1):raise ValueError('optical center stencil outside observed area')
    if source_kind not in ('external_solved_wcs','synthetic_wcs'):raise ValueError('source kind required')
    hdr={k:v for k,v in lift_wcs(wcs,info).to_header(relax=True).items()}
    return dict(schema_version=1,source_kind=source_kind,pixel_layout='raw_x_right_y_down',width_px=int(full[0]),height_px=int(full[1]),
        optical_center_xy_zero_based=center.tolist(),optical_center_provenance=center_provenance,wcs_header=hdr,site=site,clock_record=clock_record,event=event,
        combined_orientation_certificate=None)
