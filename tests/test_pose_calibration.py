import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.pose_calibration import camera_to_enu,calibrate,angle_deg,diversity,field_motion,error_px,generate

class PoseCalibrationTests(unittest.TestCase):
    def test_axes(self):
        a=camera_to_enu(0,0,0)
        np.testing.assert_allclose(a[:,2],[0,1,0],atol=1e-12)
        np.testing.assert_allclose(a.T@a,np.eye(3),atol=1e-12)
        self.assertAlmostEqual(np.linalg.det(a),1)
    def test_mount_exact(self):
        c=np.array([camera_to_enu(i*60,20+i*8,0) for i in range(6)])
        m=Rotation.from_euler('xyz',[3,-2,12],degrees=True).as_matrix()
        est,k=calibrate(c@m.T,c)
        self.assertTrue(k.all());self.assertLess(angle_deg(m,est),1e-9)
    def test_robust_outliers(self):
        c,p,r,m=generate('train_outliers',12,0)
        plain,_=calibrate(p[:12],r[:12],False);robust,k=calibrate(p[:12],r[:12],True)
        self.assertLess(angle_deg(robust,m),angle_deg(plain,m))
        self.assertEqual(k.sum(),9)
    def test_cluster(self):
        _,_,r,_=generate('cluster',12,0)
        self.assertFalse(diversity(r[:12],np.ones(12,bool)))
    def test_pole_center(self):
        # Synthetic latitude 35: north, altitude35 points at celestial pole.
        a=camera_to_enu(0,35,0)
        np.testing.assert_allclose(field_motion(a,np.zeros((1,2)),500),0,atol=1e-10)
    def test_focal_sensitivity(self):
        a=camera_to_enu(0,50,0);b=camera_to_enu(0,50.2,0)
        self.assertGreater(error_px(a,b,500),error_px(a,b,24))
    def test_insufficient(self):
        p=np.repeat(np.eye(3)[None],5,axis=0)
        self.assertIsNone(calibrate(p,p)[0])
