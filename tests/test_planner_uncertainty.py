import unittest
import numpy as np
from astrotrack.joint_budget import motion,evaluate
from astrotrack.exposure_planner import plan

class PlannerUncertaintyTests(unittest.TestCase):
    def test_pole_basis_continuity(self):
        p=np.array([[0.,0.],[100.,30.]])
        a=motion(p,[0,60],90,24,False)
        b=motion(p,[0,60],90.000001,24,False,pole_crossing=True)
        np.testing.assert_allclose(a,b,atol=1e-5)
    def test_signed_pole_tilt_not_clipped(self):
        a=evaluate(90,24,60,False,'low',geometry_signs=(1,1,1))
        b=evaluate(90,24,60,False,'low')
        self.assertGreater(a['model_max_px'],.01);self.assertLess(b['model_max_px'],1e-8)
    def test_extended_geometry_agrees_interior(self):
        p=np.array([[0.,0.],[73.,24.]])
        np.testing.assert_allclose(motion(p,[0,10],30,24,False),motion(p,[0,10],30,24,False,pole_crossing=True),atol=1e-10)
    def test_stress_never_relaxes(self):
        a=plan(75,24,durations=[15,60])
        b=plan(75,24,durations=[15,60],signed_uncertainty=True)
        self.assertEqual(b['geometry_variant_count'],9)
        for x,y in zip(a['candidates'],b['candidates']):
            self.assertGreaterEqual(y['joint_px']+1e-12,x['joint_px'])
            if y['strict_pass']:self.assertTrue(x['strict_pass'])
    def test_diagnostic_sources(self):
        r=plan(90,24,durations=[15],signed_uncertainty=True)
        self.assertIsNotNone(r['candidates'][0]['worst_case_sources']['model']['geometry_signs'])
    def test_bad_signs(self):
        with self.assertRaises(ValueError):evaluate(0,24,2,False,'low',geometry_signs=(0,1,1))
