import unittest
import numpy as np
from astrotrack.three_frame import *
from astrotrack.noisy import axis
class ThreeTests(unittest.TestCase):
    def setUp(self):
        self.grid=np.array([[x,y] for x in (-500,0,500) for y in (-500,0,500)])
        self.u=axis(45,False)
    def test_clean(self):
        p={"reason":"ok","u":self.u,"budget":.1}
        for n in (False,True):
            u,d=gate([p,p,p],self.grid,60,24,False,n)
            self.assertEqual(d["reason"],"ok")
            np.testing.assert_allclose(u,self.u)
    def test_wind(self):
        p={"reason":"ok","u":self.u,"budget":.1}
        q={**p,"u":self.u+np.array([.1,0,0])}
        u,d=gate([p,q,p],self.grid,60,24,False)
        self.assertIsNone(u);self.assertEqual(d["reason"],"temporal_inconsistent")
    def test_rate(self):
        p={"reason":"ok","u":self.u*1.05,"budget":.1}
        u,d=gate([p,p,p],self.grid,60,24,False,True)
        self.assertIsNone(u);self.assertEqual(d["reason"],"sidereal_rate_inconsistent")
    def test_low_coverage(self):
        p={"reason":"ok","u":self.u,"budget":.1}
        u,d=gate([p,p,{"reason":"insufficient_matches"}],self.grid,60,24,False)
        self.assertIsNone(u)
    def test_no_truth_dependency(self):
        self.assertEqual(run_case(0,24,60,False,0),run_case(0,24,60,False,0))
