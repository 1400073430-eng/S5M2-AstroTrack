"""Simulated isolated stars, single-image regularization vs segmented field warps."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.m70_segments import (load, scenario, schedule, np, GEOMETRIES, reference, tracks,
                                   partition, roi_grid, OUT, json, csv)
from astrotrack.field_stabilization import restore_patch, stack_region, lucy_patch
from scipy.special import ndtr

SELECT = {("Lumix S 70-300/F4.5-5.6",70,"M31"), ("Lumix S 70-300/F4.5-5.6",70,"M42"),
          ("Lumix S 70-300/F4.5-5.6",300,"M31"), ("LUMIX S 28-200/F4-7.1",150,"M42"),
          ("Lumix S 50/F1.4",50,"M31"), ("Lumix S 14-28/F4-5.6",14,"M31")}
SIGMA=1.1
SKY=100.
READ=3.
SEEDS=24
METHODS=("single","regularized","lucy5","segmented")
CROP=np.s_[12:-12,12:-12]
yy,xx=np.mgrid[-20:21,-20:21]
GRID=np.stack((xx,yy),axis=-1)


def star(offsets, sigma=SIGMA):
    """Pixel-integrated Gaussian. Total flux unity before sensor truncation."""
    p=np.asarray(offsets)
    r=np.arange(-32,34,dtype=float)-.5
    dx=np.diff(ndtr((r[None,:]-p[:,0,None])/sigma),axis=1)
    dy=np.diff(ndtr((r[None,:]-p[:,1,None])/sigma),axis=1)
    return dy.T@dx/len(p)


def shape_stats(a):
    # Report also the signed negative halo to avoid silently clipping ringing.
    w=np.maximum(a,0.)
    mean=(GRID*w[...,None]).sum(axis=(0,1))/w.sum()
    q=(GRID-mean).reshape(-1,2)
    cov=(q.T*w.ravel())@q/w.sum()
    eig=np.linalg.eigvalsh(cov)
    return dict(major_sigma_px=float(np.sqrt(eig[1])),axis_ratio=float(np.sqrt(eig[1]/eig[0])),
                negative_flux_pct=float(-np.minimum(a,0).sum()*100),
                peak=float(a.max()),centroid_px=mean.tolist())


def evaluate(row):
    lens,z,truth,m=scenario(row)
    n,_=schedule(lens,z,m)
    mids,_=partition(m,n)
    # Choose a corner from estimated motion. Leave border space for a 65 px patch.
    corners=np.array([[x,y] for x in (-2940,2940) for y in (-1960,1960)])
    pred=tracks(corners,m.t,lens,z,m)
    point=corners[np.argmax(np.linalg.norm(pred[-1]-pred[0],axis=1))]
    times=(np.arange(64*n)+.5)*row["seconds"]/(64*n)
    phases=np.array([.23,-.31])
    results=[]
    for region,origin in (("edge",point),("center",np.zeros(2))):
        pred=tracks(origin[None,:],times,lens,z,m)[:,0]-origin
        kernel=pred-pred.mean(axis=0)
        for g in GEOMETRIES:
            actual=tracks((origin+phases)[None,:],times,lens,truth,m,span=g,projector=reference)[:,0]-origin
            parts=np.array([star(a) for a in np.split(actual,n)])
            whole=parts.mean(axis=0)
            # Single-shot PSF target is centered on its actual mean, so the
            # raw baseline is not penalized for whole-image translation.
            long_ref=star([actual.mean(axis=0)])[CROP]
            short_ref=star([phases])[CROP]
            target=(long_ref,long_ref,long_ref,short_ref)
            def process(single,sub,background):
                restored=restore_patch(single,kernel) if region=="edge" else single
                rl=lucy_patch(single,kernel,background) if region=="edge" else single
                combined=stack_region(sub,[origin-32]*n,mids,GRID+origin,lens,z,m)
                return single[CROP],restored[CROP],rl[CROP],combined
            def score(ims):
                # Same central aperture and same nominal counts in every method.
                window=np.s_[10:31,10:31]
                return [float(np.linalg.norm((im-ref)[window])/np.linalg.norm(ref[window]))
                        for im,ref in zip(ims,target)]
            clean=process(whole,parts,0.)
            if region=="center" and not all(np.array_equal(clean[0],v) for v in clean[1:3]):
                raise AssertionError("center must not be sharpened")
            result=dict(lens=row["lens"],mm=row["mm"],target=row["target"],region=region,
                        span_um=g,location=origin.tolist(),seconds=row["seconds"],n=n,
                        noiseless={name:dict(nrmse=e,**shape_stats(im))
                                   for name,im,e in zip(METHODS,clean,score(clean))},noisy={})
            for flux in (1200,6000):
                errors=[]
                aperture=[]
                # Independent sky annulus, same aperture on all methods. This
                # exposes background bias from the nonnegative iterative method.
                masks=[]
                for pos in (actual.mean(axis=0),)*3+(phases,):
                    radius=np.linalg.norm(GRID-pos,axis=-1)
                    masks.append((radius<=7,(radius>=11)&(radius<=16)))
                for seed in range(SEEDS):
                    rng=np.random.default_rng(70000+seed)
                    # Share the same shot-noise realization. N reads versus 1.
                    counts=rng.poisson((flux*parts+SKY)/n)
                    once=(counts.sum(axis=0)+rng.normal(0,READ,whole.shape)-SKY)/flux
                    burst=(counts+rng.normal(0,READ,parts.shape)-SKY/n)*(n/flux)
                    images=process(once,burst,SKY/flux)
                    errors.append(score(images))
                    aperture.append([100*((im[use]-im[sky].mean()).sum()-ref[use].sum())
                        for im,ref,(use,sky) in zip(images,target,masks)])
                a=np.array(errors)
                result["noisy"][str(flux)]=dict(median_nrmse=dict(zip(METHODS,np.median(a,axis=0).tolist())),
                    aperture_bias_pct=dict(zip(METHODS,np.median(aperture,axis=0).tolist())),
                    aperture_median_abs_error_pct=dict(zip(METHODS,np.median(abs(np.asarray(aperture)),axis=0).tolist())),
                    p90_nrmse=dict(zip(METHODS,np.percentile(a,90,axis=0).tolist())),
                    wins_vs_raw=dict(zip(METHODS,(a<a[:,0,None]).sum(axis=0).tolist())))
            results.append(result)
    return results


def main():
    selected=[r for r in load() if (r["lens"],r["mm"],r["target"]) in SELECT and r["preview_s"]==180]
    if len(selected)!=len(SELECT):
        raise ValueError("incomplete stress set")
    results=[]
    for r in selected:
        results.extend(evaluate(r))
        print(r["mm"],r["target"],flush=True)
    OUT.mkdir(parents=True,exist_ok=True)
    summary=dict(simulation_only=True,hardware_approved=False,sigma_px=SIGMA,sky_e_px_total=SKY,
                 read_noise_e=READ,seeds=SEEDS,window=21,penalty=.06,lucy_iterations=5,temporal_samples_per_subframe=64,
                 data=results)
    (OUT/"pixels.json").write_text(json.dumps(summary,allow_nan=False,indent=2),encoding="utf8")
    with (OUT/"pixels.csv").open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.writer(f)
        w.writerow(["lens","mm","target","region","span_um","seconds","n","method","major_sigma_px",
                    "axis_ratio","negative_flux_pct","clean_nrmse","median_1200","median_6000"])
        for r in results:
            for name in METHODS:
                v=r["noiseless"][name]
                w.writerow([r[k] for k in ("lens","mm","target","region","span_um","seconds","n")]+
                           [name,v["major_sigma_px"],v["axis_ratio"],v["negative_flux_pct"],v["nrmse"]]+
                           [r["noisy"][s]["median_nrmse"][name] for s in ("1200","6000")])


if __name__=="__main__":
    main()
