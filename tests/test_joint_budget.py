import unittest
import numpy as np
from scipy.spatial.distance import pdist
from astrotrack.model import project_motion
from astrotrack.joint_budget import motion,pose,image,support,evaluate

class JointBudgetTests(unittest.TestCase):
    def test_vector_oracle(self):
        p=np.array([[0.,0.],[500.,300.],[-1000.,-600.]])
        for d in (-75,0,90):
            for o in (False,True):
                q=motion(p,[0.,11.,60.],d,24,o)
                np.testing.assert_allclose(q,[project_motion(p,t,d,24,o) for t in (0.,11.,60.)],atol=1e-10)
    def test_fit(self):
        p=np.array([[-1,-1],[-1,1],[1,-1],[1,1]],float)
        tr=np.array([[.2,-.3],[1.,2.]])
        a=np.array([.02,-.1])
        q=image(p,tr,a);t,b=pose(p,q)
        np.testing.assert_allclose(t,tr,atol=1e-12);np.testing.assert_allclose(a,b,atol=1e-12)
    def test_support_encloses(self):
        p=np.random.default_rng(9).normal(size=(10,3,2));lo,hi=support(p)
        d=np.array([pdist(p[:,i]).max() for i in range(3)])
        self.assertTrue(np.all(lo<=d+1e-12));self.assertTrue(np.all(hi>=d-1e-12))
    def test_ideal(self):
        r=evaluate(90,24,15,False,'ideal')
        self.assertLess(r['model_max_px'],1e-8)
        self.assertLess(r['timing_max_px'],1e-8)
        self.assertTrue(r['strict_sample_pass'])
    def test_closure(self):
        r=evaluate(45,24,15,True,'medium')
        self.assertLess(r['closure_px'],1e-10)
        self.assertLessEqual(r['joint_center_max_upper_px'],r['sum_center_max_upper_px']+1e-9)
