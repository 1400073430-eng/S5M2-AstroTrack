import unittest
import numpy as np
from scipy.spatial.distance import pdist
from astrotrack.nonideal import diameter_bounds,simulate

class NonidealTests(unittest.TestCase):
    def test_bounds(self):
        p=np.random.default_rng(42).normal(size=(100,2))
        lo,hi=diameter_bounds(p); d=pdist(p).max()
        self.assertLessEqual(lo,d+1e-12); self.assertGreaterEqual(hi,d-1e-12)
    def test_line(self):
        lo,hi=diameter_bounds([[0,0],[3,4],[1,2]])
        self.assertLessEqual(lo,5); self.assertGreaterEqual(hi,5)
    def test_static_translation_invariance(self):
        a=simulate(45,2,False,'baseline',dt=.002)
        b=simulate(45,2,False,'static_offset',dt=.002)
        self.assertAlmostEqual(a['roi_upper_px'],b['roi_upper_px'],places=9)
        self.assertNotAlmostEqual(a['endpoint_norm_px'],b['endpoint_norm_px'])
    def test_drift_and_quantization(self):
        a=simulate(0,10,False,'baseline',dt=.002)
        b=simulate(0,10,False,'drift_0.3',dt=.002)
        c=simulate(0,10,False,'quant_0.25',dt=.002)
        self.assertGreater(b['roi_upper_px'],a['roi_upper_px'])
        self.assertGreater(c['roi_upper_px'],a['roi_upper_px'])
    def test_zero(self):
        self.assertEqual(diameter_bounds(np.ones((3,2))),(0.,0.))
    def test_reproducible(self):
        self.assertEqual(simulate(75,2,True,'combined_mid',dt=.002,seed=4),
                         simulate(75,2,True,'combined_mid',dt=.002,seed=4))
