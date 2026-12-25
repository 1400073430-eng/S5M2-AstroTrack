import unittest
from astrotrack.row_timing import compute
from scripts.run_row_timing_matrix import create,run
from astrotrack.time_bridge import NS
class TestRowTiming(unittest.TestCase):
    def get(self,case='normal',mode='shared'):
        r,c,*_=create('tight',30,60,0,mode,case);return compute(r,c,500,str(60*NS))
    def test_shared(self):
        r=self.get();self.assertEqual(r['status'],'conditional_row_timing');self.assertEqual(r['duration_mode'],'independent_paired_duration')
        self.assertEqual(r['duration_budget'],'pass');self.assertGreater(int(r['row_midpoint_offset_bound_ns']),0)
    def test_differential(self):
        a=self.get();b=self.get(mode='differential')
        self.assertGreater(b['duration_only_bound_px'],a['duration_only_bound_px'])
    def test_no_duration_cert(self):self.assertEqual(self.get('no_duration_certificate')['duration_mode'],'independent_edges')
    def test_no_row_cert(self):self.assertEqual(self.get('no_row_certificate')['status'],'unavailable')
    def test_bad_cert(self):self.assertEqual(self.get('bad_duration_certificate')['status'],'invalid')
    def test_truth(self):
        r=run('tight',30,60,500,0,'shared','normal');self.assertTrue(r['duration_truth_covered']);self.assertTrue(r['midpoint_truth_covered'])
    def test_clock(self):
        r,c,*_=create('tight',30,60,0,'shared');c['session_id']='wrong';self.assertEqual(compute(r,c,500,str(60*NS))['status'],'invalid')
