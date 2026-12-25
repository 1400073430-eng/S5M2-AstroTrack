import unittest
from astrotrack.time_bridge import ns,ceil_rate,bridge,relative_duration,synth

class TimeBridgeTests(unittest.TestCase):
    def test_integer_precision(self):
        self.assertEqual(ns('1800000000000000001'),1800000000000000001)
        for v in (1,'01','-1','1e9','9223372036854775808'):
            with self.assertRaises(ValueError):ns(v)
    def test_rounding(self):self.assertEqual(ceil_rate(1,1),1)
    def test_normal(self):
        for p in ('tight','moderate','loose'):
            for seed in range(10):
                r=synth('normal',p,seed)
                self.assertTrue(r['utc_truth_covered']);self.assertTrue(r['duration_truth_covered'])
    def test_faults(self):
        for c,w in (('wall_jump','inconsistent'),('no_utc_certificate','unknown'),('no_rate_certificate','unknown'),('reboot','invalid'),('stale','stale'),('reordered','invalid')):
            self.assertEqual(synth(c,'moderate',0)['utc_status'],w)
    def test_wrong_common_anchor(self):
        r=synth('common_false_certificate','tight',0)
        self.assertEqual(r['utc_status'],'bounded');self.assertFalse(r['utc_truth_covered'])
    def test_relative_separate_from_utc(self):
        r=synth('wall_jump','loose',0)
        self.assertEqual(r['utc_status'],'inconsistent');self.assertTrue(r['duration_truth_covered'])
    def test_cross_session_duration(self):
        a={'session_id':'a','mono_ns':'100','event_uncertainty_ns':'0'}
        b={'session_id':'b','mono_ns':'200','event_uncertainty_ns':'0'}
        self.assertEqual(relative_duration(a,b,30)['status'],'invalid')
