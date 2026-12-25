import unittest
import numpy as np
from astrotrack.motion_metrology import marker_grid,render,fit_frames,temporal,truth,alias_check

class MotionMetrologyTests(unittest.TestCase):
    def test_noiseless_pose(self):
        p=marker_grid();z=np.array([[.4,-.3,.2],[-.1,.1,-.3]])
        result=fit_frames(p,render(p,z),np.ones((2,len(p)),bool))
        np.testing.assert_allclose(result,z,atol=1e-7)
    def test_missing_rejected(self):
        p=marker_grid(); valid=np.zeros((1,len(p)),bool)
        self.assertTrue(np.isnan(fit_frames(p,np.zeros((1,len(p),2)),valid)).all())
    def test_outlier(self):
        p=marker_grid(); z=np.array([[.1,.2,.3]])
        obs=render(p,z);obs[0,0]+=10
        v=np.ones((1,len(p)),bool)
        plain=fit_frames(p,obs,v,False);robust=fit_frames(p,obs,v,True)
        self.assertLess(np.linalg.norm(robust-z),np.linalg.norm(plain-z)/5)
    def test_temporal(self):
        t=np.arange(1201)/20
        c,r=temporal(t,truth(t,'mixed'))
        np.testing.assert_allclose(c[1],[.16,-.1,.12],atol=1e-12)
        np.testing.assert_allclose(r,0,atol=1e-12)
    def test_alias(self):self.assertLess(alias_check(),1e-10)
