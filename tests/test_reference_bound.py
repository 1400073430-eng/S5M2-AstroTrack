import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.reference_bound import reference_bound,adjudicate,run_case
from astrotrack.pose_calibration import camera_to_enu,field_motion
from astrotrack.optimize import grid

class RefBoundTests(unittest.TestCase):
    def test_zero(self):self.assertEqual(reference_bound(24,60,0,0),0)
    def test_larger_focal(self):self.assertGreater(reference_bound(500,60,.03,.01),reference_bound(24,60,.03,.01))
    def test_geometric_certificate(self):
        rng=np.random.default_rng(93)
        for f in (14,24,100,500):
            p,c,_=grid(f,False,17);p=p[c]
            for i in range(40):
                a=camera_to_enu(rng.uniform(0,360),rng.uniform(10,90),rng.uniform(-180,180))
                axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
                b=a@Rotation.from_rotvec(axis*np.radians(.08)).as_matrix()
                err=np.linalg.norm(field_motion(a,p,f,60)-field_motion(b,p,f,60.05),axis=1).max()
                self.assertLessEqual(err,reference_bound(f,60,.08,.05)+1e-9)
    def test_certificate_gate(self):
        self.assertEqual(adjudicate(.40,.15)[0],'uncertain')
        self.assertEqual(adjudicate(.20,.15)[0],'pass')
        self.assertEqual(adjudicate(.80,.15)[0],'fail')
        self.assertEqual(adjudicate(.01,None)[0],'uncertain')
    def test_oracle(self):
        a=run_case('clean',0,500,'moderate')
        self.assertLessEqual(a['actual_ref_error_px'],a['reference_error_bound_px'])
        self.assertLessEqual(a['lower_px'],a['actual_px'])
        self.assertGreaterEqual(a['upper_px'],a['actual_px'])
    def test_invalid_input(self):
        with self.assertRaises(ValueError):reference_bound(0,60,.1,.1)
