import unittest
import numpy as np
from astrotrack.timed_metrology import *
class TimedTests(unittest.TestCase):
    def test_diameter(self):
        self.assertAlmostEqual(diameter([[0,0],[1,1],[-1,0],[0,0]]),np.sqrt(5))
        self.assertEqual(diameter([[0,0],[2,0],[-1,0]]),3.)
    def test_pulse_interior(self):
        p=path([0,30,60],"pulse25ms",30)
        self.assertEqual(diameter(p),1.5)
        self.assertEqual(np.linalg.norm(p[-1]-p[0]),0.)
    def test_linear(self):
        self.assertEqual(diameter(path([0,30,60],"linear15",30)),1.5)
    def test_bound(self):
        noise=np.zeros((5,2))
        for kind in ("linear15","pulse25ms","overshoot"):
            r=run_one(kind,20,0,noise)
            self.assertTrue(r["conditional_bound_holds"])
    def test_deterministic(self):
        noise=np.array([[0.,0.],[.01,.02],[-.01,.02]])
        self.assertEqual(run_one("pulse25ms",20,1,noise),run_one("pulse25ms",20,1,noise))
