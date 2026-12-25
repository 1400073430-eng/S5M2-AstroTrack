import unittest
from astrotrack.pentax_benchmark import target,compare
from astrotrack.optimized_planner import evaluate
class PentaxBenchmark(unittest.TestCase):
    def test_exact_published(self):
        self.assertEqual(target(24,0),300);self.assertEqual(target(100,0),170);self.assertEqual(target(200,45),140)
    def test_unsupported(self):
        self.assertIsNone(target(500,0));self.assertIsNone(target(24,30));self.assertIsNone(target(75,45))
    def test_300(self):
        r=evaluate(0,24,300,.5,profile='ideal',scan_ms=0)
        self.assertGreater(r['geometry_lower_px'],1);self.assertFalse(r['strict_pass'])
    def test_pole(self):
        r=evaluate(90,24,300,.5,profile='ideal',scan_ms=0)
        # Midpoint piecewise-linear rotation is exact for pole in the ideal image-plane model.
        self.assertLess(r['direct_px'],1e-7)
    def test_visual_bound(self):
        r=evaluate(45,100,170,.5)
        self.assertGreaterEqual(r['summed_p90_px']+1e-7,r['direct_p90_px'])
        self.assertGreaterEqual(r['summed_median_px']+1e-7,r['direct_median_px'])
    def test_profile_override(self):
        from astrotrack.joint_budget import PROFILES
        a=evaluate(90,100,60,.5,profile="ideal",scan_ms=0)
        b=evaluate(90,100,60,.5,error_profile=PROFILES["ideal"],scan_ms=0)
        self.assertAlmostEqual(a["direct_px"],b["direct_px"])
        with self.assertRaises(ValueError):evaluate(90,100,60,.5,error_profile={"delay":-1})
    def test_overrange(self):
        with self.assertRaises(ValueError):evaluate(45,100,301,.5)
    def test_no_claim(self):
        r=compare(200,0,.25,refine=False)
        self.assertEqual(r['pentax_reference_s'],80);self.assertEqual(r['target']['seconds'],80)
        self.assertFalse(r['actual_camera_verified']);self.assertEqual(r['range_status'],'unknown')
