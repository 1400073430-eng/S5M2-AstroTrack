import unittest
from unittest.mock import patch
from astrotrack.exposure_planner import plan,DEFAULT_BUDGET,METRICS,DEMAND_KEYS

class PlannerTests(unittest.TestCase):
    def test_reference_75(self):
        a=plan(75,24,durations=[60,30])
        self.assertEqual(a['largest_strict_passing_tested_s'],30)
        self.assertEqual(a['largest_image_passing_tested_s'],60)
        self.assertIn('model',a['candidates'][1]['strict_blockers'])
        self.assertFalse(a['actual_camera_verified'])
        self.assertIsNone(a['real_camera_maximum_s'])
    def test_equator_shorter_than_15(self):
        a=plan(0,24,durations=[5,10,15])
        self.assertTrue(a['candidates'][0]['strict_pass'])
        self.assertFalse(a['candidates'][-1]['strict_pass'])
    def test_no_passing(self):
        self.assertIsNone(plan(0,24,profile='medium',durations=[15,60])['largest_strict_passing_tested_s'])
    def test_custom_budget(self):
        b=dict(DEFAULT_BUDGET,model=.01)
        self.assertFalse(plan(0,24,durations=[5],budget=b)['candidates'][0]['strict_pass'])
    def test_polar_caveat_and_span(self):
        a=plan(90,24,durations=[5],dec_span=1)
        self.assertTrue(a['polar_clamp_caveat'])
        self.assertEqual(a['tested_declinations_deg'],[89,90])
    def test_nonmonotonic_candidate_search(self):
        def fake(dec,focal,sec,portrait,profile,dt):
            return {v:(.6 if k=='model' and sec==10 else 0.) for k,v in METRICS.items()} | {'demand_'+k:0. for k in DEMAND_KEYS}
        with patch('astrotrack.exposure_planner.evaluate',side_effect=fake):
            a=plan(0,24,durations=[20,10,5,10])
        self.assertEqual(a['strict_passing_candidates_s'],[5.,20.])
    def test_input_validation(self):
        for kw in ({'dec':91},{'focal':0},{'durations':[0]},{'durations':[]},{'dec_span':float('nan')},{'budget':{'model':.5}}):
            with self.subTest(kw=kw),self.assertRaises(ValueError):
                plan(**dict({'dec':0,'focal':24}|kw))
