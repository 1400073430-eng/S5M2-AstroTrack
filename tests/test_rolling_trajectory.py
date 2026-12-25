import unittest
import numpy as np
from astrotrack.rolling_trajectory import positions,position_oracle,run_case,edge_roots
class TestRollingTrajectory(unittest.TestCase):
    def test_oracle(self):
        p=np.array([[320.,-600.],[1000.,300.]])
        for r in (0,31,90):
            for m in ('fixed','center_translation'):
                a=positions(p,[5.,15.],30,500,r,m)
                b=np.array([position_oracle(q,t,30,500,r,m) for q,t in zip(p,[5.,15.])])
                np.testing.assert_allclose(a,b,atol=1e-8)
    def test_zero_scan(self):
        r=run_case(500,30,90,60,0,'shared','fixed')
        self.assertLess(r['max_global_centroid_difference_px'],1e-8)
        self.assertLess(r['max_duration_deviation_ms'],1e-8)
    def test_shared_nearly_cancels(self):
        a=run_case(500,0,90,60,30,'shared','fixed')
        self.assertLess(a['max_duration_deviation_ms'],5)
        self.assertGreater(a['max_midpoint_offset_ms'],10)
    def test_diff_scan(self):
        a=run_case(500,0,90,60,30,'shared','fixed')
        b=run_case(500,0,90,60,30,'differential','fixed')
        self.assertGreater(b['max_duration_deviation_ms'],a['max_duration_deviation_ms'])
    def test_center_translation(self):
        np.testing.assert_allclose(positions(np.zeros((2,2)),[0,60],30,500,90,'center_translation'),0)
    def test_unsupported(self):
        with self.assertRaises(ValueError):edge_roots(np.zeros((1,2)),0,24,0,60,.5,.5,'fixed')
