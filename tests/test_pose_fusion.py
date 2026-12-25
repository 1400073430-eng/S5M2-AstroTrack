import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.pose_fusion import fuse, UP, azimuth, distance, heading_shift_bound
from astrotrack.pose_calibration import camera_to_enu
from astrotrack.pose_record import wxyz, quat

T=1000000000
def rec(**kw): return dict(session_id='s',sample_ns=T,time_radius_ns=0,calibration_valid=True,bound_deg=1.,**kw)
def pose(r,b=1.,star=False):
    d=rec(frame='camera_to_enu_true',quaternion_wxyz=wxyz(r),independent_reference=star)
    d['bound_deg']=b;return d
def gravity(r,b=.1):
    d=rec(frame='camera_optical_up',vector=r.inv().apply(UP).tolist(),static_valid=True)
    d['bound_deg']=b;return d
def f(**kw):return fuse(session_id='s',target_ns=T,angular_rate_bound_deg_s=2.,**kw)

class Fusion(unittest.TestCase):
    def setUp(self):self.r=Rotation.from_matrix(camera_to_enu(135,40,12))
    def test_tilt_only(self):self.assertEqual(f(gravity=gravity(self.r))['status'],'tilt_only')
    def test_no_sources(self):self.assertEqual(f()['status'],'unavailable')
    def test_phone_only(self):self.assertEqual(f(phone=pose(self.r))['selected'],'phone')
    def test_star_preferred(self):self.assertEqual(f(phone=pose(self.r),star=pose(self.r,.03,True))['selected'],'star')
    def test_star_untrusted(self):self.assertEqual(f(star=pose(self.r,.03))['status'],'unavailable')
    def test_stale(self):
        p=pose(self.r);p['sample_ns']=T-200000001
        self.assertEqual(f(phone=p)['rejected']['phone'],'stale')
    def test_time_inflation(self):
        p=pose(self.r);p['sample_ns']=T-100000000
        self.assertAlmostEqual(f(phone=p)['bound_deg'],1.2)
    def test_uncalibrated(self):
        g=gravity(self.r);g['calibration_valid']=False
        self.assertEqual(f(gravity=g)['status'],'unavailable')
    def test_dynamic(self):
        g=gravity(self.r);g['static_valid']=False
        self.assertEqual(f(gravity=g)['status'],'unavailable')
    def test_frame(self):
        p=pose(self.r);p['frame']='magnetic'
        self.assertEqual(f(phone=p)['status'],'unavailable')
    def test_session(self):
        g=gravity(self.r);g['session_id']='else'
        self.assertEqual(f(gravity=g)['status'],'unavailable')
    def test_missing_bound(self):
        p=pose(self.r);p['bound_deg']=None
        self.assertEqual(f(phone=p)['status'],'unavailable')
    def test_gravity_conflict(self):
        bad=Rotation.from_euler('x',5,degrees=True)*self.r
        self.assertEqual(f(phone=pose(bad),gravity=gravity(self.r))['status'],'conflict')
    def test_phone_star_conflict(self):
        bad=Rotation.from_euler('z',5,degrees=True)*self.r
        self.assertEqual(f(phone=pose(bad),star=pose(self.r,.03,True))['status'],'conflict')
    def test_heading(self):
        p=pose(Rotation.from_euler('x',.8,degrees=True)*self.r)
        p['heading']=dict(optical_axis='z',azimuth_deg=azimuth(self.r.apply(UP)),bound_deg=.1,true_north=True,calibration_valid=True,target_ns=T,session_id='s')
        o=f(phone=p,gravity=gravity(self.r))
        self.assertEqual(o['selected'],'gravity_heading'); self.assertLess(distance(quat(o['quaternion_wxyz']),self.r),o['bound_deg'])
    def test_heading_degenerate(self):
        r=Rotation.from_matrix(camera_to_enu(15,90,0));p=pose(r)
        p['heading']=dict(optical_axis='z',azimuth_deg=15,bound_deg=.1,true_north=True,calibration_valid=True,target_ns=T,session_id='s')
        self.assertEqual(f(phone=p,gravity=gravity(r))['rejected']['heading'],'heading_near_vertical')
    def test_common_false_certificate(self):
        yaw=Rotation.from_euler('z',3,degrees=True)*self.r
        o=f(phone=pose(yaw,.1),gravity=gravity(self.r),star=pose(yaw,.03,True))
        self.assertEqual(o['status'],'conditional_pose')
        self.assertGreater(distance(quat(o['quaternion_wxyz']),self.r),o['bound_deg'])
    def test_tangent(self):
        self.assertIsNone(heading_shift_bound(20,.1))
        self.assertAlmostEqual(heading_shift_bound(10,1),10)
