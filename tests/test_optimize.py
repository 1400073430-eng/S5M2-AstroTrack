import unittest
import numpy as np
from astrotrack.optimize import *

class OptimizationTests(unittest.TestCase):
    def test_rigid(self):
        p,_,_=grid(24,False)
        tr=np.array([2.,-5.]); q=apply(p,tr,.003)
        t,a=weighted_fit(p,q,np.ones(len(p)))
        np.testing.assert_allclose(t,tr,atol=1e-10)
        self.assertAlmostEqual(a,.003,places=12)
    def test_diameter_nonmonotonic(self):
        h=np.array([[[0.,0.]],[[2.,0.]],[[-1.,0.]],[[0.,0.]]])
        np.testing.assert_allclose(diameters(h),[3.])
    def test_lower_bound(self):
        p=np.array([[0.,0.],[2.,0.]])
        q=np.array([[0.,0.],[4.,0.]])
        self.assertEqual(endpoint_pair_bound(p,q),1.)
        self.assertAlmostEqual(endpoint_pair_bound(p,apply(p,[1,2],.1)),0.)
    def test_minimax_translation(self):
        p,center,_=grid(24,False)
        tr,theta=approx_minimax(p[center],p[center]+[2,7])
        np.testing.assert_allclose(tr,[2,7],atol=1e-8)
        self.assertAlmostEqual(theta,0.,places=10)
    def test_bound_and_objectives(self):
        r=evaluate(0,24,60,False,step=10,n=9)
        for m in r["metrics"].values():
            self.assertGreaterEqual(m["center_max"]+1e-8,r["endpoint_center_max_lower_bound"])
        self.assertLess(r["metrics"]["center_only"]["center_median"],r["metrics"]["global"]["center_median"])
    def test_grid_portrait(self):
        p,c,k=grid(24,True)
        self.assertEqual(int(c.sum()),81)
        self.assertEqual(int(k.sum()),4)
        self.assertEqual(max(p[:,0]),2000)
