"""Pinhole star motion and ideal image-plane rigid fit (offline only)."""
import math
import numpy as np

OMEGA = 2 * math.pi / 86164.0905
PIXEL_UM = 35_600 / 6000

def geometry(focal_mm, portrait=False):
    if not math.isfinite(focal_mm) or focal_mm <= 0:
        raise ValueError("positive finite focal length required")
    w, h = (4000, 6000) if portrait else (6000, 4000)
    return w, h, focal_mm * 1000 / PIXEL_UM

def basis(dec_deg, portrait=False):
    if not math.isfinite(dec_deg) or abs(dec_deg) > 90:
        raise ValueError("declination outside [-90,90]")
    d = math.radians(dec_deg)
    x = np.array([0., -1., 0.]) # west, right on a north-up sky view
    y = np.array([math.sin(d), 0., -math.cos(d)]) # south/down
    z = np.array([math.cos(d), 0., math.sin(d)])
    if portrait:
        x, y = y, -x
    return np.column_stack((x, y, z))

def project_motion(points, t, dec_deg, focal_mm, portrait=False):
    """Return positions of fixed stars in a non-tracking camera at t seconds."""
    p = np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or not np.isfinite(p).all():
        raise ValueError("finite Nx2 points required")
    if not math.isfinite(t):
        raise ValueError("finite time required")
    _, _, f = geometry(focal_mm, portrait)
    b = basis(dec_deg, portrait)
    rays = np.column_stack((p / f, np.ones(len(p)))) @ b.T
    a = -OMEGA * t
    r = np.array([[math.cos(a), -math.sin(a),0.],
                  [math.sin(a),math.cos(a),0.],[0.,0.,1.]])
    v = rays @ r.T @ b
    if np.any(v[:,2] <= 0):
        raise ValueError("star left forward-facing projection")
    return f * v[:,:2] / v[:,2,None]

def spherical_oracle(points, t, dec_deg, focal_mm, portrait=False):
    """Independent scalar spherical-coordinate (RA/Dec) reference."""
    _, _, f = geometry(focal_mm, portrait)
    d = math.radians(dec_deg)
    c, s = math.cos(d), math.sin(d)
    out = []
    for x, y in np.asarray(points, dtype=float):
        if portrait: x, y = -y, x
        # Invert gnomonic coordinates, then advance hour angle.
        u, v = -x/f, -y/f  # east, north
        rho = math.hypot(u,v)
        if rho == 0:
            ra, dd = 0., d
        else:
            ang = math.atan(rho)
            dd = math.asin(math.cos(ang)*s + v*math.sin(ang)*c/rho)
            ra = math.atan2(u*math.sin(ang), rho*c*math.cos(ang)-v*s*math.sin(ang))
        ra -= OMEGA*t
        q = s*math.sin(dd)+c*math.cos(dd)*math.cos(ra)
        xx = -f*math.cos(dd)*math.sin(ra)/q
        yy = -f*(c*math.sin(dd)-s*math.cos(dd)*math.cos(ra))/q
        if portrait: xx, yy = yy, -xx
        out.append((xx,yy))
    return np.array(out)

def fit_rigid(source, target):
    """Proper rotation + translation, least-squares optimal on sampled points."""
    p, q = np.asarray(source,float), np.asarray(target,float)
    pc, qc = p.mean(axis=0), q.mean(axis=0)
    u, _, vt = np.linalg.svd((p-pc).T @ (q-qc))
    d = np.eye(2)
    d[1,1] = np.linalg.det(vt.T @ u.T)
    r = vt.T @ d @ u.T
    trans = qc - r @ pc
    residual = q - (p @ r.T + trans)
    return trans, math.atan2(r[1,0],r[0,0]), residual

def samples(focal_mm, portrait):
    w,h,_ = geometry(focal_mm,portrait)
    # 9x9 full-frame grid including center and four corners.
    xx, yy = np.meshgrid(np.linspace(-w/2,w/2,9),np.linspace(-h/2,h/2,9))
    return np.column_stack((xx.ravel(),yy.ravel()))

def evaluate(dec, focal, duration, portrait):
    pts = samples(focal,portrait)
    w,h,_ = geometry(focal,portrait)
    center = (abs(pts[:,0]) <= w/4) & (abs(pts[:,1]) <= h/4)
    corners = (abs(pts[:,0]) == w/2) & (abs(pts[:,1]) == h/2)
    rows, residuals = [], []
    oracle_max = 0.
    for t in np.linspace(0,duration,int(duration)+1):
        q=project_motion(pts,t,dec,focal,portrait)
        oracle_max=max(oracle_max,float(np.max(np.linalg.norm(q-spherical_oracle(pts,t,dec,focal,portrait),axis=1))))
        tr, angle, res=fit_rigid(pts,q)
        residuals.append(res)
        rows.append(dict(t_s=float(t), dx_um=float(tr[0]*PIXEL_UM),dy_um=float(tr[1]*PIXEL_UM),
                         roll_urad=angle*1e6,fit_rms_px=float(np.sqrt(np.mean(np.sum(res**2,axis=1))))))
    # sampled pairwise diameter over time (not merely start/end).
    rr=np.array(residuals)
    diam=np.zeros(len(pts))
    for i in range(len(rr)):
        diam=np.maximum(diam,np.linalg.norm(rr[i:]-rr[i],axis=2).max(axis=0))
    drift=project_motion([[0.,0.]],duration,dec,focal,portrait)[0]
    return dict(dec_deg=dec,focal_mm=focal,duration_s=duration,portrait=portrait,
                uncompensated_center_px=float(np.linalg.norm(drift)),
                uncompensated_center_um=float(np.linalg.norm(drift)*PIXEL_UM),
                fit_center_median_px=float(np.median(diam[center])),
                fit_center_p90_px=float(np.percentile(diam[center],90)),
                fit_corner_max_px=float(max(diam[corners])),oracle_max_px=oracle_max,
                end_roll_deg=math.degrees(rows[-1]["roll_urad"]/1e6)),rows
