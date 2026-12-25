import unittest
from astrotrack.row_joint_budget import evaluate,window_bounds
import numpy as np
from astrotrack.joint_budget import evaluate as original
class TestRowJoint(unittest.TestCase):
    def test_zero_scan(self):
        a=evaluate(30,24,15,False,'low',0,'window')
        b=original(30,24,15,False,'low',dt=.1)
        for x,y in [('model_px','model_max_px'),('timing_px','timing_max_px'),('execution_px','execution_max_px'),('sum_px','sum_center_max_upper_px')]:
            self.assertAlmostEqual(a[x],b[y],places=8)
    def test_scan_shared(self):
        a=evaluate(30,500,15,False,'low',30,'window')
        self.assertLess(a['effective_duration_max_deviation_ms'],1)
        self.assertGreater(a['effective_midpoint_offset_ms'],5)
    def test_no_hardware_claim(self):
        a=evaluate(30,24,15,False,'ideal',30,'extended')
        self.assertEqual(a['hardware_range_status'],'unknown')
        self.assertFalse(a['actual_camera_verified'])
    def test_bad_scan(self):
        with self.assertRaises(ValueError):evaluate(30,24,15,False,'low',1000,'window')
    def test_exact_right_endpoint(self):
        t=np.array([0.,1.,2.]);g=np.array([[-2.],[-1.],[-1e-15]])
        self.assertAlmostEqual(window_bounds(t,g)[0],2.)
