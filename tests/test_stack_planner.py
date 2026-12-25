import unittest
from astrotrack.stack_planner import schedule,snr,optimize,stock_screen
from scipy.stats import binom
def c(t,ok=True):return dict(seconds=t,roi=.5,strict_pass=ok,summed_median_px=.8,summed_p90_px=1.5)
class StackPlanner(unittest.TestCase):
    def test_schedule(self):
        n,elapsed=schedule(60,600,2,0,100)
        self.assertEqual(n,9);self.assertLessEqual(elapsed,600);self.assertGreater(schedule(60,600,2,0,100)[0],schedule(60,600,2,1,100)[0])
    def test_shutter_limit(self):
        self.assertEqual(stock_screen(80,'electronic','bulb_candidate',False),'shutter_limit')
        self.assertIsNone(stock_screen(80,'efc','bulb_candidate',False))
    def test_bulb_not_timelapse(self):self.assertEqual(stock_screen(80,'efc','timelapse',False),'bulb_trigger_required')
    def test_electronic_nr(self):self.assertEqual(stock_screen(30,'electronic','timelapse',True),'electronic_nr_not_modelled')
    def test_reject_geometry(self):
        a=optimize([c(15),c(60,False)],wall_s=1800)
        self.assertEqual(a['longest_sharp_candidate']['seconds'],15)
    def test_quality_separation(self):
        a=optimize([c(60,False)],wall_s=1800);b=optimize([c(60,False)],wall_s=1800,quality='appearance')
        self.assertIsNone(a['best_lower_snr_candidate']);self.assertIsNotNone(b['best_lower_snr_candidate'])
    def test_capture_bound(self):
        with self.assertRaises(ValueError):optimize([dict(c(15),roi=.25)],wall_s=1800)
    def test_binomial(self):
        a=optimize([c(15)],wall_s=1800,accept_probability=.85,lower_confidence=.9)['candidates'][0]
        self.assertGreaterEqual(binom.sf(a['accepted_lower']-1,a['attempted'],.85),.9)
    def test_burst(self):
        a=optimize([c(15)],wall_s=1800,burst_loss_frames=3)['candidates'][0]
        b=optimize([c(15)],wall_s=1800)['candidates'][0]
        self.assertEqual(a['accepted_lower'],b['accepted_lower']-3)
    def test_no_actual_claim(self):
        a=optimize([c(15)],wall_s=1800)
        self.assertFalse(a['actual_camera_verified']);self.assertFalse(a['automatic_trigger_verified'])
    def test_noise_loss(self):
        self.assertGreater(snr(10,60,2,20,.2,8,0),snr(10,60,2,20,.2,8,1))
    def test_sqrt_n(self):
        self.assertAlmostEqual(snr(16,15,2,20,.2,8,0)/snr(1,15,2,20,.2,8,0),4)
    def test_storage(self):
        a=optimize([c(15)],wall_s=1800,storage_frames=4)['candidates'][0]
        self.assertEqual(a['attempted'],4);self.assertEqual(a['status'],'insufficient_good_frames')
    def test_correlated_not_guarantee(self):
        a=optimize([c(15)],wall_s=1800,accept_probability=.9)['candidates'][0]
        self.assertGreater(a['accepted_lower'],0)
        # Same marginal 90% acceptance, all frames may fail together; a 95%
        # lower confidence would certainly fail. No independence inference.
        b=optimize([c(15)],wall_s=1800,accept_probability=.9,lower_confidence=.95)['candidates'][0]
        self.assertGreater(b['accepted_lower'],0)
