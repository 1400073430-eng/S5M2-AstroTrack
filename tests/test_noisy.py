import unittest
import numpy as np
from astrotrack.noisy import *
class NoisyTests(unittest.TestCase):
    def test_axis_oracle(self):
        p=np.array([[0.,0.],[1000.,-500.],[-2000.,500.]])
        for d in (0,45,75):
            for portrait in (False,True):
                np.testing.assert_allclose(predict(p,axis(d,portrait),60,24,portrait),spherical_oracle(p,60,d,24,portrait),atol=1e-8)
    def test_association_permutation(self):
        a=np.array([[0.,0.],[30.,20.],[-50.,30.]])
        b=(a+[2,1])[[2,0,1]]
        i,j=associate(a,b,a+[2,1],.1)
        np.testing.assert_allclose(b[j],a[i]+[2,1])
    def test_fitting(self):
        rng=np.random.default_rng(12)
        a=rng.uniform(-1000,1000,(40,2))
        b=predict(a,axis(45,False),20,24,False)
        b[0]+=2
        r,inliers,reason=fit(a,b,20,24,False)
        self.assertEqual(reason,"ok")
        self.assertFalse(inliers[0])
        np.testing.assert_allclose(r[0],axis(45,False),atol=1e-5)
    def test_psf(self):
        rng=np.random.default_rng(15)
        c=np.array([22.2,-52.4])
        q=psf_measure(c,10000,rng,gradient=2)
        self.assertLess(np.linalg.norm(q-c),.1)
    def test_seed_reproducibility(self):
        a=run_case(0,24,60,False,0)
        b=run_case(0,24,60,False,0)
        self.assertEqual(a,b)
if __name__=="__main__": unittest.main()
