import unittest
from astrotrack.exposure_planner import plan, RANGE_KEYS
from astrotrack.joint_budget import evaluate
class LongFocalTests(unittest.TestCase):
    def test_500mm(self):
        a=plan(0,500,profile='ideal',durations=[60])
        r=a['candidates'][0]
        self.assertAlmostEqual(r['range_demand']['radial_mm'],2.188,delta=.005)
        self.assertEqual(r['range_screen'],'unknown')
        self.assertIsNone(a['largest_optical_and_range_passing_tested_s'])
    def test_portrait_axes(self):
        a=evaluate(0,500,60,False,'ideal')
        b=evaluate(0,500,60,True,'ideal')
        self.assertAlmostEqual(a['demand_x_mm'],b['demand_y_mm'],places=9)
    def test_pole_roll(self):
        a=evaluate(90,500,60,False,'ideal')
        self.assertLess(a['demand_radial_mm'],1e-9)
        self.assertAlmostEqual(a['demand_roll_deg'],.2507,places=3)
    def test_range_partial_and_fail(self):
        a=plan(0,500,profile='ideal',durations=[60],range_limits={'radial_mm':1.})
        self.assertEqual(a['candidates'][0]['range_screen'],'fail')
        b=plan(0,500,profile='ideal',durations=[60],range_limits={'radial_mm':3.})
        self.assertEqual(b['candidates'][0]['range_screen'],'unknown')
    def test_full_range_screen(self):
        a=plan(0,24,profile='ideal',durations=[5],range_limits={k:10. for k in RANGE_KEYS})
        self.assertEqual(a['largest_optical_and_range_passing_tested_s'],5)
        self.assertFalse(a['actual_camera_verified'])
    def test_invalid_long_focal(self):
        with self.assertRaises(ValueError):plan(0,501,durations=[5])
