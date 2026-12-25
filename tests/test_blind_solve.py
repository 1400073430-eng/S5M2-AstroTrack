import unittest
import numpy as np
from astrotrack.blind_solve import project_catalog,render,detect
class BlindSolveTests(unittest.TestCase):
    def test_center_projection(self):
        p,k=project_catalog([83,263],[-5,5],83,-5,15,24)
        np.testing.assert_allclose(p[0],[599.5,399.5],atol=1e-9)
        self.assertTrue(k[0]);self.assertFalse(k[1])
    def test_centroids(self):
        p=np.array([[300.25,200.4],[600.6,400.3],[900.7,500.8]])
        s=detect(render(p,np.array([4.,5.,6.]),0))
        self.assertEqual(len(s),3);self.assertLess(np.max(np.linalg.norm(s-p,axis=1)),.1)
    def test_blank(self):
        self.assertEqual(len(detect(render(np.empty((0,2)),np.empty(0),0,'blank'))),0)
