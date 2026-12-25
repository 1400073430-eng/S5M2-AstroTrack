import unittest
from astrotrack.three_frame import run_case
class RetryTests(unittest.TestCase):
    def test_no_change_before_retry(self):
        base=run_case(0,24,60,False,0)
        r=run_case(0,24,60,False,0,retry=True)
        self.assertEqual({k:v for k,v in r['results'].items() if k in base['results']},base['results'])
    def test_bound(self):
        for seed in (0,7,9):
            r=run_case(0,24,120,False,seed,retry=True)
            for k,b in (('retry_three','three_frame'),('retry_plus_rate','three_plus_rate')):
                x=r['results'][k];y=r['results'][b]
                self.assertEqual(x['retried'],not y['accepted'])
                self.assertIn(x['pre_seconds'],(40,60))
                if y['accepted']:self.assertEqual({a:b for a,b in x.items() if a!='retried'},y)
    def test_persistent_deterministic(self):
        a=run_case(0,24,60,False,30,retry=True,persistent=True)
        b=run_case(0,24,60,False,30,retry=True,persistent=True)
        self.assertEqual(a,b)
