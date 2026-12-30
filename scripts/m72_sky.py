"""Offline sky, camera posture and field regression. No live input or actuator I/O."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from scripts.m71_preview import (np,math,csv,json,Counter,ProcessPoolExecutor,argparse,
    example,PITCH,PIXEL_UM,estimate,evaluate,reference,GEOMETRIES,L,DEFAULT,design,refine)
from scripts.m70_segments import audit
from scripts.run_center_tracking import PROFILES
from astrotrack.lens_projection import _optics,_inverse_radius
from scipy.spatial.transform import Rotation

OUT=ROOT/"results/M2-72"
# latitude, declination, local hour angle in hours (west positive), roll
POSES=[
 ("M42_east",25,-5.391,-2,0),("M42_meridian",0,-5.391,0,90),
 ("M42_west",-30,-5.391,3,-90),("M31_east",50,41.26875,-4,45),
 ("M31_meridian",35,41.26875,0,180),("M31_west",35,41.26875,5,-135),
 ("equator_east",0,0,-5.5,359.9),("equator_west",0,0,2.25,0.1),
 ("zenith",35,35,0,135),("nadir",-15,15,12,-45),
 ("south_pole",-72,-89.95,9,90),("north_pole",72,89.95,-10,-90),
 ("polar_north",68,88.5,11.5,-179.9),("polar_south",-68,-88.5,-11.5,179.9),
 ("horizon",0,0,6,30),("horizon_up",0,0,-5.9,-30),
 ("south_field",-35,-50,-2.5,60),("cross_equator",25,-25,1,-60),
 ("low_north",45,70,12,110),("southern_transit",-58,-60,0,270),
 ("north_field",70,57,5,75),("equatorial_low",-20,20,-4.5,15),
 ("west_mid",10,10,3.2,-105),("south_high",-15,-20,1.2,-15),
]
PROFILES=sorted(PROFILES,key=lambda p:(p["focal"],p["model"]))
STEPS=(60,30,15,8,4,2,1)
ERRORS=(ValueError,ArithmeticError,np.linalg.LinAlgError)


def pointing(lat,dec,ha,roll):
    if not np.isfinite([lat,dec,ha,roll]).all() or abs(lat)>90 or abs(dec)>90 or abs(ha)>12:
        raise ValueError("out_of_range_pointing")
    (sp,sd,sh),(cp,cd,ch)=np.sin(np.radians([lat,dec,15*ha])),np.cos(np.radians([lat,dec,15*ha]))
    u=np.array([-cd*sh,cp*sd-sp*cd*ch,sp*sd+cp*cd*ch])
    north=np.array([sd*sh,cp*cd+sp*sd*ch,sp*cd-cp*sd*ch])
    # Image x right, y down and z forward.
    camera=Rotation.from_matrix(np.column_stack((np.cross(u,north),-north,u)))*Rotation.from_euler("z",-roll,degrees=True)
    az=None if np.linalg.norm(u[:2])<1e-12 else math.degrees(math.atan2(u[0],u[1]))%360
    return camera,az,math.degrees(math.asin(np.clip(u[2],-1.,1.)))


def half_cone(p):
    lens=dict(p,pixel_ratio=PITCH/PIXEL_UM)
    _,_,f,unit,abc=_optics(lens,[0,0,math.log(p["focal"]/50)+.002,1.06])
    rd=(math.hypot(3000,2000)+1300/PITCH)/unit
    radius=_inverse_radius(np.array([rd]),abc)[0]
    return math.degrees(math.atan(radius*unit/f))


def visibility(alt,cone):
    if alt<=1e-8:
        return "below_or_horizon"
    if alt<5:
        return "very_low"
    if alt<=cone:
        return "partial_field"
    return "clear"


def orient(i,j):
    p=PROFILES[i]
    name,lat,dec,ha,roll=POSES[j]
    cam,az,alt=pointing(lat,dec,ha,roll)
    cone=half_cone(p)
    info=dict(i=i,j=j,lens=p["model"],mm=int(p["focal"]),target=name,
              lat=lat,dec=dec,ha=ha,roll=roll,az=az,alt=alt,cone=cone,
              visibility=visibility(alt,cone),preview_s=90,seed=100*i+j)
    return info,(lat,dec,roll,cam)


def fixture(row,pose):
    return example(row["target"],lens_key=(row["lens"],row["mm"]),seed=row["seed"],
                   pixel_ratio=PITCH/PIXEL_UM,preview_s=row["preview_s"],pointing=pose)


def diagnostic(err):
    s=str(err)
    return s if len(s)<90 and "\n" not in s else type(err).__name__


def test(job):
    i,j=job
    row,pose=orient(i,j)
    if row["visibility"]!="clear":
        return dict(row,status=row["visibility"])
    try:
        data,lens,truth=fixture(row,pose)
        z,f=estimate(lens,data)
        row.update(source=f["source"],held_center_px=f["chosen_center_p95_px"],
                   held_full_px=f["chosen_field_p95_px"])
    except ERRORS as exc:
        return dict(row,status="pre_reject",reason=diagnostic(exc))
    history=[]
    for seconds in STEPS:
        try:
            result=evaluate(lens,z,f,seconds,data["phase_ms"],truth,dense=False)
        except ERRORS as exc:
            return dict(row,status="plan_error",reason=diagnostic(exc),attempts="|".join(history))
        history.append(str(seconds)+"="+result["status"])
        if result["status"] in ("pass","truth_failed"):
            return dict(row,**result,attempts="|".join(history))
    return dict(row,status="no_duration",attempts="|".join(history))


def deep(row):
    # Re-evaluate the chosen duration, without searching for a new one.
    info,pose=orient(row["i"],row["j"])
    assert info["target"]==row["target"] and info["lens"]==row["lens"] and info["mm"]==row["mm"]
    data,lens,truth=fixture(row,pose)
    z,f=estimate(lens,data)
    t=row["seconds"]
    r=evaluate(lens,z,f,t,data["phase_ms"],truth,dense=True)
    out=dict(info,screen_center_px=row["center_px"],screen_full_px=row["full_px"],**r)
    if r["status"]!="pass":
        return out
    lens=dict(lens,scenario_caps=L["scenario_caps"],field_reserve_px=f["chosen_field_p95_px"]*t/f["validation_span_s"])
    m=refine(lens,z,design(lens,z,t,"balanced",GEOMETRIES),GEOMETRIES,DEFAULT,keep_initial_roll=True)
    try:
        out.update(audit(row,lens,z,truth,m,True))
        out["burst"]="pass" if out["geometric_pass"] and out["center_preserved"] else "failed"
    except ERRORS as exc:
        out.update(burst="rejected",reason=diagnostic(exc))
    return out


def select(rows):
    good=[r for r in rows if r["status"]=="pass"]
    ids=set()
    def take(group,col):
        if group:
            best=max(group,key=lambda r:r[col])
            ids.add((best["i"],best["j"]))
    for mm in sorted({r["mm"] for r in good}):
        take([r for r in good if r["mm"]==mm],"model_px")
    for j in range(len(POSES)):
        take([r for r in good if r["j"]==j],"full_px")
    for model in sorted({r["lens"] for r in good}):
        take([r for r in good if r["lens"]==model],"center_px")
    for col in ("full_px","center_px","radial_um","phase_px"):
        take(good,col)
    return [r for r in good if (r["i"],r["j"]) in ids]


def read(tag):
    return list(map(json.loads,(OUT/(tag+".jsonl")).read_text(encoding="utf8").splitlines()))


def run(tag,fn,jobs,n):
    path=OUT/(tag+".jsonl")
    if path.exists():
        raise FileExistsError("Choose a new directory for a fresh run or use --summary")
    with ProcessPoolExecutor(n) as pool,path.open("x",encoding="utf8") as fh:
        for idx,row in enumerate(pool.map(fn,jobs),1):
            fh.write(json.dumps(row,allow_nan=False)+"\n")
            fh.flush()
            if idx%50==0 or tag=="audit":
                print(idx,len(jobs),row["target"],row["status"],row.get("burst",""),flush=True)


def summary(tag):
    rows=read(tag)
    pairs={(r["i"],r["j"]) for r in rows}
    needed=({(i,j) for i in range(len(PROFILES)) for j in range(len(POSES))} if tag=="sky"
            else {(r["i"],r["j"]) for r in select(read("sky"))})
    if len(rows)!=len(pairs) or pairs!=needed:
        raise ValueError("incomplete coverage")
    with (OUT/(tag+".csv")).open("w",encoding="utf-8-sig",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
    good=[r for r in rows if r["status"]=="pass"]
    base=dict(synthetic=True,hardware_approved=False,tag=tag,total=len(rows),
        counts=dict(Counter(r["status"] for r in rows)),passed=len(good),
        times=dict(Counter(r["seconds"] for r in good)),reasons=dict(Counter(r["reason"] for r in rows if "reason" in r)),
        bursts=dict(Counter(r["burst"] for r in rows if "burst" in r)),
        pass_models=len({r["lens"] for r in good}),pass_profiles=len({r["i"] for r in good}),
        pass_focals=len({r["mm"] for r in good}),pass_poses=len({r["j"] for r in good}))
    print(base)
    base["stats"]={}
    for k in ("center_px","model_px","full_px","radial_um","phase_px","center_before_px","edge_before_px",
              "center_after_px","edge_after_px","frames","edge_plus_drift_px","center_plus_drift_px"):
        sub=[r for r in good if k in r]
        if not sub:
            continue
        worst=max(sub,key=lambda r:r[k])
        base["stats"][k]=dict(median=float(np.median([r[k] for r in sub])),maximum=worst[k],
            lens=worst["lens"],mm=worst["mm"],target=worst["target"],seconds=worst["seconds"])
    (OUT/(tag+".json")).write_text(json.dumps(base,allow_nan=False,indent=2),encoding="utf8")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,7),default=4)
    parser.add_argument("--audit",action="store_true")
    parser.add_argument("--summary",action="store_true")
    parser.add_argument("--out",type=Path,default=OUT)
    args=parser.parse_args()
    OUT=args.out
    OUT.mkdir(exist_ok=True,parents=True)
    tag="audit" if args.audit else "sky"
    if not args.summary:
        if args.audit:
            run(tag,deep,select(read("sky")),args.workers)
        else:
            run(tag,test,[(i,j) for i in range(len(PROFILES)) for j in range(len(POSES))],args.workers)
    summary(tag)
