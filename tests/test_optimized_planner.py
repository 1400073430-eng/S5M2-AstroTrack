import unittest
from astrotrack.optimized_planner import evaluate,recommend
class Planner(unittest.TestCase):
    def test_bound(self):
        a=evaluate(0,24,60,.5)
        self.assertGreater(a['geometry_lower_px'],1)
        self.assertGreaterEqual(a['direct_px']+1e-7,a['geometry_lower_px'])
        self.assertGreaterEqual(a['joint_px']+1e-7,a['direct_px'])
        self.assertFalse(a['strict_pass'])
    def test_ideal_pole(self):
        a=evaluate(90,24,60,.5,profile='ideal',scan_ms=0)
        self.assertLess(a['joint_px'],1e-8)
    def test_crop_separate(self):
        a=evaluate(0,24,60,.25);b=evaluate(0,24,60,.5)
        self.assertLess(a['geometry_lower_px'],b['geometry_lower_px'])
    def test_invalid(self):
        with self.assertRaises(ValueError):evaluate(0,501,30,.5)
        with self.assertRaises(ValueError):evaluate(0,24,30,0)
        with self.assertRaises(ValueError):evaluate(0,24,30,.5,sign=0)
    def test_no_range(self):
        r=recommend(30,24,.5,[5],refine=False)
        self.assertEqual(r['candidates'][0]['range_status'],'unknown')
        self.assertIsNone(r['real_camera_maximum_s'])
        self.assertIsNone(r['largest_with_hypothetical_range_s'])
    def test_range_reject(self):
        r=recommend(0,24,.5,[5],radial_limit_mm=0.,roll_limit_deg=0.,refine=False)
        self.assertEqual(r['candidates'][0]['range_status'],'fail')
    def test_signed(self):
        r=recommend(30,24,.5,[15],refine=False)['candidates'][0]
        for sign in (-1,1):
            a=evaluate(30,24,15,.5,sign=sign)
            self.assertGreaterEqual(r['joint_px'],a['joint_px'])
    def test_refinement_no_loosen(self):
        a=recommend(30,24,.5,[5],refine=False)['candidates'][0]
        b=recommend(30,24,.5,[5],refine=True)['candidates'][0]
        self.assertTrue(b['refined']);self.assertGreaterEqual(b['joint_px'],a['joint_px'])
    def test_no_extrapolation(self):
        r=recommend(30,24,.5,[5,15,60],refine=False)
        self.assertIn(r['largest_strict_sample_s'],[5,15,60,None])
    def test_signed_pole_no_clip(self):
        a=evaluate(90,24,30,.5,sign=-1);b=evaluate(90,24,30,.5,sign=1)
        self.assertGreater(a['pose_optics_px'],0);self.assertGreater(b['pose_optics_px'],0)
    def test_independent_geometry_signs(self):
        a=evaluate(30,24,15,.5,sign=-1,geometry_signs=(1,-1,1))
        self.assertGreaterEqual(a["joint_px"]+1e-8,a["direct_px"])
        with self.assertRaises(ValueError):evaluate(30,24,15,.5,geometry_signs=(1,0,1))
    def test_corner_sweep_not_looser(self):
        a=recommend(30,24,.5,[5],refine=False)
        b=recommend(30,24,.5,[5],refine=False,geometry_corners=True)
        self.assertEqual(b["scope"],"16_geometry_timing_sign_samples")
        self.assertGreaterEqual(b["candidates"][0]["joint_px"],a["candidates"][0]["joint_px"])
    def test_full_frame_label(self):
        r=recommend(30,24,1.,[5],refine=False)
        self.assertEqual(r['nominal_roi_px'],[6000,4000]);self.assertFalse(r['actual_camera_verified'])
