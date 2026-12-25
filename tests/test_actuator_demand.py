import unittest
import numpy as np
from astrotrack.actuator_demand import *
class DemandTests(unittest.TestCase):
    def test_response(self):
        t=np.arange(1001)*.001
        np.testing.assert_allclose(response(np.ones(len(t)),.001,.1),1-np.exp(-t/.1),atol=1e-14)
    def test_reference(self):
        self.assertAlmostEqual(float(reference(60)*PIXEL_UM),105.0071,places=3)
    def test_hold_vs_linear(self):
        z=simulate("hold",500,200,100)
        a=simulate("linear",500,200,100)
        self.assertGreater(z["diameter_px"],a["diameter_px"])
    def test_continuous_period_independent(self):
        a=simulate("continuous",10,50,10);b=simulate("continuous",500,50,10)
        self.assertEqual(a["diameter_px"],b["diameter_px"])
    def test_halfpixel(self):
        self.assertGreater(simulate("half_pixel",10,0,10)["diameter_px"],.35)
    def test_convergence(self):
        a=simulate("hold",500,200,100);b=simulate("hold",500,200,100,.5)
        self.assertLess(abs(a["diameter_px"]-b["diameter_px"]),.01)
    def test_envelope(self):
        a=envelope(75,24,60,False)
        self.assertGreater(a["roll_peak_centered_deg"],.2)
        self.assertGreater(a["corner_peak_centered_um"],a["corner_peak_midpoint_um"])
