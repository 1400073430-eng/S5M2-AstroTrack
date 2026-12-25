import unittest
import numpy as np
from astrotrack.trail import *
class TrailTests(unittest.TestCase):
    def test_flux_and_reference(self):
        for sigma in (.65,1.):
            p=model(X.ravel(),Y.ravel(),.23,.31,sigma,1.2,-.4)
            self.assertAlmostEqual(float(p.sum()),1.,places=4)
            t=truth(.23,.31,sigma,np.hypot(1.2,.4),np.arctan2(-.4,1.2),"linear").ravel()
            self.assertLess(np.max(abs(t-p)),.001)
    def test_sign_invariance(self):
        a=model(X.ravel(),Y.ravel(),0,0,.7,1,.5)
        b=model(X.ravel(),Y.ravel(),0,0,.7,-1,-.5)
        np.testing.assert_allclose(a,b,atol=1e-14)
    def test_noiseless(self):
        p=truth(.2,.1,.8,0,0,"linear")*8000+55
        q=truth(-.1,.3,.8,1.5,.4,"linear")*10000+55
        ref=(p,np.sqrt(p+10),np.ones_like(p,bool),False)
        long=(q,np.sqrt(q+10),np.ones_like(q,bool),False)
        for m in ("all_neutral","green"):
            r=estimate(ref,long,m);self.assertTrue(r["valid"])
            self.assertAlmostEqual(r["length"],1.5,delta=.04)
    def test_deterministic(self):
        self.assertEqual(run_case(1.,30,.65,9500,0,"linear"),run_case(1.,30,.65,9500,0,"linear"))
    def test_saturation(self):
        p=(X,np.ones_like(X),np.ones_like(X,bool),True)
        self.assertEqual(estimate(p,p,"green")["reason"],"saturation")
