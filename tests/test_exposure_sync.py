import unittest
from scripts.run_exposure_sync_matrix import fixture
from astrotrack.exposure_sync import exposure_sync
class TestExposureSync(unittest.TestCase):
    def get(self,case):
        x,_=fixture('tight',2,24,0,case);return exposure_sync(x)
    def test_normal(self):
        r=self.get('normal');self.assertEqual(r['status'],'conditional_timing');self.assertEqual(r['pose_reference']['status'],'bounded_pair')
        self.assertFalse(r['actual_camera_verified'])
    def test_no_file_timestamps(self):self.assertEqual(self.get('command')['reason'],'no_independent_exposure_witness')
    def test_row_unknown(self):self.assertEqual(self.get('row_unknown')['reason'],'row_exposure_skew_unknown')
    def test_digest(self):self.assertEqual(self.get('wrong_digest')['status'],'invalid')
    def test_utc_jump(self):self.assertEqual(self.get('utc_jump')['status'],'unavailable')
    def test_gap(self):self.assertEqual(self.get('gap')['reason'],'pose_gap_during_exposure')
    def test_reboot(self):self.assertEqual(self.get('reboot')['status'],'invalid')
    def test_wrong_reference(self):self.assertEqual(self.get('late_reference')['pose_reference']['reason'],'star_reference_event_mismatch')
    def test_no_midpoint_certificate(self):self.assertEqual(self.get('uncertified_midpoint')['pose_reference']['reason'],'integrated_image_midpoint_not_certified')
