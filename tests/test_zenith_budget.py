import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.pose_calibration import camera_to_enu
from astrotrack.pose_record import wxyz,quat
from astrotrack.pose_fusion import UP,azimuth,distance
from astrotrack.zenith_budget import adaptive_fusion,evaluate,project
T=10**9
def rec(**kw):return dict(session_id='s',sample_ns=T,time_radius_ns=0,calibration_valid=True,**kw)
def make(alt):
    r=Rotation.from_matrix(camera_to_enu(67,alt,27))
    p=rec(frame='camera_to_enu_true',quaternion_wxyz=wxyz(Rotation.from_euler('x',.8,degrees=True)*r),bound_deg=1.5)
    g=rec(frame='camera_optical_up',vector=r.inv().apply(UP).tolist(),bound_deg=.15,static_valid=True)
    def h(axis,name):return dict(optical_axis=name,azimuth_deg=azimuth(r.apply(axis)),bound_deg=.2,true_north=True,calibration_valid=True,target_ns=T,session_id='s')
    return r,dict(session_id='s',target_ns=T,angular_rate_bound_deg_s=0.,phone=p,gravity=g),h(UP,'z'),h(np.array([1,0,0]),'x')
class Zenith(unittest.TestCase):
    def test_vertical_switch(self):
        r,k,z,x=make(90)
        a=adaptive_fusion(**k,headings=[z]);b=adaptive_fusion(**k,headings=[z,x])
        self.assertEqual(a['selected'],'phone');self.assertEqual(b['heading_axis'],'x')
        self.assertLess(distance(quat(b['quaternion_wxyz']),r),b['bound_deg'])
    def test_missing(self):
        _,k,z,x=make(90);x['calibration_valid']=False
        self.assertEqual(adaptive_fusion(**k,headings=[z,x])['selected'],'phone')
    def test_stale_heading(self):
        _,k,z,x=make(90);x['target_ns']-=1
        self.assertEqual(adaptive_fusion(**k,headings=[z,x])['selected'],'phone')
    def test_conflict(self):
        _,k,z,x=make(90);x['azimuth_deg']+=15
        self.assertEqual(adaptive_fusion(**k,headings=[x])['status'],'conflict')
    def test_star_only(self):
        r,k,_,_=make(90);k['phone']=None
        s=rec(frame='camera_to_enu_true',quaternion_wxyz=wxyz(r),bound_deg=.04,independent_reference=True)
        self.assertEqual(adaptive_fusion(**k,star=s)['selected'],'star')
    def test_projection(self):
        r,_,_,_=make(30);p=np.array([[0.,0.],[100.,200.]])
        self.assertTrue(np.allclose(project(p,[0.],r,24,35)[0],p))
    def test_independent_projection(self):
        from astrotrack.pose_calibration import field_motion
        r,_,_,_=make(89.99);p=np.array([[0.,0.],[100.,200.],[-1250.,850.]])
        for t in (0.,15.,60.):
            self.assertTrue(np.allclose(project(p,[t],r,24,35)[0]-p,field_motion(r.as_matrix(),p,24,t,35),atol=1e-9))
    def test_budget_zero_errors(self):
        r,_,_,_=make(30)
        a=evaluate(r,r,24,15,scan_ms=0,delay=0,clock_rate=0,jitter=0,drift=0,osc=0,focal_fraction=0)
        self.assertLess(a['pose_focal_px'],1e-10);self.assertLess(a['timing_px'],1e-10);self.assertLess(a['execution_px'],1e-10)
        self.assertAlmostEqual(a['geometry_px'],a['direct_center_px'])
    def test_budget_bound(self):
        r,_,_,_=make(90);p=Rotation.from_euler('z',.3,degrees=True)*r
        a=evaluate(r,p,500,60)
        self.assertLessEqual(a['direct_center_px'],a['summed_px']+1e-8)
        self.assertEqual(a['range_status'],'unknown')
    def test_half_step(self):
        r,_,_,_=make(75)
        a=evaluate(r,r,24,60,dt=.25);b=evaluate(r,r,24,60,dt=.125)
        self.assertLess(abs(a['summed_px']-b['summed_px']),.01)
