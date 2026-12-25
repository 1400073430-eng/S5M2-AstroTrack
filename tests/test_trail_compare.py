import unittest
import numpy as np
from astrotrack.trail_compare import *
class CompareTests(unittest.TestCase):
    def test_zero(self):
        x=X.ravel();y=Y.ravel()
        np.testing.assert_allclose(kernel(x,y,0,0,.7,"zero"),kernel(x,y,0,0,.7,"linear",0,0),atol=1e-14)
    def test_competition_ambiguity(self):
        f={"zero":{"bic":20,"length":0,"interval":None},
           "linear":{"bic":10,"length":1.5,"interval":[1.4,1.6]},
           "step":{"bic":12,"length":1,"interval":[.9,1.1]},
           "dwell":{"bic":19,"length":1,"interval":[.9,1.1]}}
        self.assertEqual(classify(f)["decision"],"uncertain")
        f["step"]["bic"]=20
        self.assertEqual(classify(f)["decision"],"above")
    def test_motion_model(self):
        x=X.ravel();y=Y.ravel()
        t=truth(0,0,.8,1.5,0,"step").ravel()
        self.assertLess(np.max(abs(t-kernel(x,y,0,0,.8,"step",1.5,0))),.003)
    def test_deterministic(self):
        self.assertEqual(run_case(1,30,.65,9500,0,"linear"),run_case(1,30,.65,9500,0,"linear"))
