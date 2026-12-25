import unittest
from astrotrack.optical_witness import decode,edge_interval
from scripts.run_optical_witness_matrix import fixture
class TestOpticalWitness(unittest.TestCase):
    def result(self,c):return decode(fixture('tight',30,2,0,c)[0])
    def test_valid(self):
        r=self.result('normal');self.assertEqual(r['status'],'conditional_witness');self.assertFalse(r['actual_camera_verified'])
    def test_unknown_rows(self):self.assertEqual(self.result('missing_coverage')['status'],'bands_only')
    def test_extremes(self):self.assertEqual(self.result('missing_extreme')['status'],'bands_only')
    def test_saturation(self):self.assertEqual(self.result('saturated')['reason'],'unbounded_edge')
    def test_missed_window(self):self.assertEqual(self.result('missed_window')['status'],'unavailable')
    def test_contradiction(self):self.assertEqual(self.result('contradictory')['status'],'invalid')
    def test_fraction(self):
        with self.assertRaises(ValueError):edge_interval([dict(start_ns='0',end_ns='1000',usable=True,fraction_ppm=1000001,fraction_uncertainty_ppm=1)],'start',0)
    def test_exact_fraction(self):
        s=[dict(start_ns='1000',end_ns='2000',usable=True,fraction_ppm=500000,fraction_uncertainty_ppm=0),dict(start_ns='2000',end_ns='3000',usable=True,fraction_ppm=1000000,fraction_uncertainty_ppm=0)]
        self.assertEqual(edge_interval(s,'start',0)['lower_ns'],1500);self.assertEqual(edge_interval(s,'start',0)['upper_ns'],1500)
