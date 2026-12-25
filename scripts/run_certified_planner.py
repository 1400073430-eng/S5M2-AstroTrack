import copy,itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.certified_planner import plan_record,projected_perturbation
from astrotrack.exposure_sync import exposure_sync
from astrotrack.wcs_pose import synthetic_header
from astrotrack.zenith_budget import project
from astrotrack.pose_calibration import camera_to_enu
from astrotrack.rigid_limit import roi_grid
from scripts.run_exposure_sync_matrix import fixture
PROFILES={'tight':(.01,.0001,.0001,.001,.01),'moderate':(.04,.001,.001,.01,.04),'loose':(.3,.003,.01,.05,.10)}
def bundle(profile,focal,sec,seed):
    po,fo,lat,lag,err=PROFILES[profile]
    e,_=fixture(profile,sec,focal,seed)
    # Historical UTC for local IERS; the generated WCS is also synthetic.
    shift=(1800000000-1735689600)*10**9
    for a in e['clock_record']['anchors']:a['utc_ns']=str(int(a['utc_ns'])-shift)
    t=exposure_sync(e);assert t['status']=='conditional_timing'
    w,_,original_focal=synthetic_header('normal',seed)
    for k in ('CD1_1','CD1_2','CD2_1','CD2_2'):w['wcs_header'][k]*=original_focal/focal
    w['event']=t['midpoint_event'];w['clock_record']=e['clock_record'];w['frame_sha256']=e['frame_sha256']
    w['combined_orientation_certificate']=dict(covers=['solution','optical_center','site','epoch','atmosphere','transform'],provenance='synthetic bound only',bound_deg=po)
    c=dict(session_id=e['clock_record']['session_id'],frame_sha256=e['frame_sha256'],independently_bounded=True,provenance='synthetic bound only')
    return dict(schema_version=1,exposure_bundle=e,wcs_input=w,roi_fraction=.5,angular_rate_bound_deg_s=.1,
        midpoint_reference_condition='independently_bounded',midpoint_reference_provenance='synthetic stationary scene',
        optical_certificate=dict(c,scope='focal_site',focal_fraction=fo,latitude_error_deg=lat,pixel_geometry_confirmed=True,wcs_scale_fraction=.001,unmodeled_spatial_error_px=0.),
        execution_certificate=dict(c,scope='sensor_coordinate_error_and_lag_all_rows',control_time_error_s=lag,position_error_px=err))
def faults(b,kind):
    b=copy.deepcopy(b)
    if kind=='wcs_digest':b['wcs_input']['frame_sha256']='b'*64
    elif kind=='wcs_stale':b['wcs_input']['event']['mono_ns']=str(int(b['wcs_input']['event']['mono_ns'])+1)
    elif kind=='wcs_uncertified':del b['wcs_input']['combined_orientation_certificate']
    elif kind=='no_midpoint':b['midpoint_reference_condition']='unknown'
    elif kind=='focal_missing':del b['optical_certificate']['focal_fraction']
    elif kind=='exec_uncertified':b['execution_certificate']['independently_bounded']=False
    elif kind=='exec_frame':b['execution_certificate']['frame_sha256']='b'*64
    elif kind=='row_unknown':b['exposure_bundle']['witness']['row_edge_bound_ns']=None
    elif kind=='pose_conflict':
        b['phone']=dict(session_id=b['exposure_bundle']['clock_record']['session_id'],sample_ns=int(b['wcs_input']['event']['mono_ns']),
          time_radius_ns=0,calibration_valid=True,frame='camera_to_enu_true',quaternion_wxyz=[1,0,0,0],bound_deg=.01)
    elif kind=='false_focal_unit':b['optical_certificate']['focal_fraction']=12
    elif kind=='wcs_site_bad':b['wcs_input']['site']['latitude_deg']=999
    elif kind=='wcs_scale':b['wcs_input']['wcs_header']['CD1_1']*=2
    elif kind=='unknown_spatial':del b['optical_certificate']['unmodeled_spatial_error_px']
    elif kind=='bad_clock':b['exposure_bundle']['clock_record']['rate_bound_ppm']=None
    return b
def independent(seed,focal,roi,sec,profile):
    rng=np.random.default_rng(seed)
    po,fo,lat,lag,err=PROFILES[profile]
    q=Rotation.from_matrix(camera_to_enu(rng.uniform(0,360),rng.uniform(25,90),rng.uniform(-180,180)))
    axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
    true=q*Rotation.from_rotvec(axis*np.radians(rng.uniform(-po,po)))
    ll=35+rng.uniform(-lat,lat);ff=focal*(1+rng.uniform(-fo,fo))
    p=roi_grid(focal,roi,9); t=np.linspace(-sec/2,sec/2,21)
    a=projected_perturbation(focal,roi,sec,po,lat,fo)
    nominal=project(p,t,q,focal,35)
    actual=project(p,t,true,ff,ll)
    error=float(np.linalg.norm(actual-nominal,axis=-1).max())
    bound=a['pose_displacement_px']+a['focal_displacement_px']
    return dict(seed=seed,focal=focal,roi=roi,seconds=sec,profile=profile,actual=error,bound=bound,covered=error<=bound+1e-8)
def joint_truth(b,o,seed):
    # Deliberate independent truth draw inside the declared conditions,
    # not a second fit of the observed result.
    from astrotrack.wcs_pose import adapt
    from astrotrack.pose_record import quat
    from astrotrack.rigid_limit import minimax,sensor_coordinates
    from astrotrack.joint_budget import support
    rng=np.random.default_rng(seed)
    r=quat(adapt(b['wcs_input'])['reference']['quaternion_wxyz'])
    d=b['optical_certificate'];e=b['execution_certificate'];f=o['focal_mm'];roi=o['roi_fraction'];sec=o['seconds']
    axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
    true=r*Rotation.from_rotvec(axis*np.radians(rng.uniform(-o['pose_bound_deg'],o['pose_bound_deg'])))
    lat=b['wcs_input']['site']['latitude_deg'];actual_lat=lat+rng.uniform(-d['latitude_error_deg'],d['latitude_error_deg'])
    actual_f=f*(1+rng.uniform(-d['focal_fraction'],d['focal_fraction']))
    p=roi_grid(f,roi,9);v=roi_grid(f,roi,12);nodes=np.array([-sec/2,0,sec/2])
    fits=[minimax(p,z) for z in project(p,nodes,r,f,lat)]
    tr=np.stack([z[0] for z in fits]);a=np.unwrap([z[1] for z in fits])
    t=np.linspace(-sec/2,sec/2,121)
    et=np.linspace(*rng.uniform(-o['edge_bound_s'],o['edge_bound_s'],2),len(t))
    actual_t=t+et
    ctl=np.clip(actual_t+rng.uniform(-e['control_time_error_s'],e['control_time_error_s']),nodes[0],nodes[-1])
    trans=np.stack([np.interp(ctl,nodes,tr[:,j]) for j in (0,1)],axis=-1)
    angle=np.interp(ctl,nodes,a)
    xy=sensor_coordinates(project(v,actual_t,true,actual_f,actual_lat),trans,angle)
    phi=rng.uniform(0,2*np.pi,(len(t),len(v)));amp=rng.uniform(0,e['position_error_px'],phi.shape)
    xy+=np.stack((amp*np.cos(phi),amp*np.sin(phi)),axis=-1)
    _,upper=support(xy-v)
    actual=float(max(upper))
    return dict(seed=seed,focal=f,seconds=sec,actual_px=actual,bound_px=o['joint_px'],covered=actual<=o['joint_px']+1e-8)

def main():
    normals=[];joint=[]
    for profile,focal,sec,seed in itertools.product(PROFILES,(24,100,500),(15,60),(6,7)):
        b=bundle(profile,focal,sec,seed);o=plan_record(b,dt=.025)
        assert o['status'] in ('conditional_pass','conditional_reject'),o
        normals.append(dict(profile=profile,seed=seed,**o))
        joint.extend(dict(profile=profile,fixture_seed=seed,**joint_truth(b,o,1000+seed+j)) for j in range(3))
    kinds=('wcs_digest','wcs_stale','wcs_uncertified','no_midpoint','focal_missing','exec_uncertified','exec_frame','row_unknown','pose_conflict','false_focal_unit','wcs_site_bad','bad_clock','wcs_scale','unknown_spatial')
    neg=[]
    for k in kinds:
        for seed in (6,7):
            o=plan_record(faults(bundle('tight',24,15,seed),k),dt=.025)
            neg.append(dict(kind=k,seed=seed,**o))
    assert all(x['status']=='unavailable' for x in neg),neg
    truth=[independent(seed,f,r,s,p) for seed,f,r,s,p in itertools.product(range(20),(24,100,500),(.25,.5,1.),(15,60),PROFILES)]
    assert all(x['covered'] for x in truth)
    assert all(x['covered'] for x in joint)
    summary=dict(normal=normals,negative=neg,truth_count=len(truth),truth_covered=sum(x['covered'] for x in truth),
                 worst_ratio=max(x['actual']/x['bound'] for x in truth),joint_truth=joint,joint_covered=sum(x['covered'] for x in joint))
    pathlib.Path('results/M2-27.json').write_text(json.dumps(summary,separators=(',',':'),allow_nan=False)+'\n')
    for f in (24,100,500):
        columns=list(truth[0])
        pathlib.Path(f'results/M2-27-{f}.json').write_text(json.dumps(dict(columns=columns,rows=[[r[k] for k in columns] for r in truth if r['focal']==f]),separators=(',',':'),allow_nan=False)+'\n')
    print('normal',len(normals),'passes',sum(r['status']=='conditional_pass' for r in normals),'negative',len(neg),'truth',summary['truth_count'],'max ratio',summary['worst_ratio'],'joint',summary['joint_covered'])
if __name__=='__main__':main()
