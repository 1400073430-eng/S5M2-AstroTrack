import unittest
from astrotrack.android_import import sample_capture,import_capture
from astrotrack.pose_record import validate_pair
class ImportTests(unittest.TestCase):
    def cert(self):
        return dict(session_id='synthetic-raw-session',independent_provenance='synthetic bound fixture',
                    event_uncertainty_ns='1000000',orientation_uncertainty_deg=.02,declination_deg_east=7,
                    declination_uncertainty_deg=.03,rate_bound_ppm=30,utc_anchor_uncertainty_ns='1000000',angular_rate_bound_deg_s=6.)
    def test_normal(self):
        r=import_capture(sample_capture())
        self.assertEqual(r['summary']['sample_count'],100)
        self.assertFalse(r['calibration_ready']);self.assertEqual(r['certificate_status'],'missing')
    def test_invalid(self):
        for k in ('duplicate','bad_quat','early_callback','wrong_frame','interrupted'):
            with self.subTest(k=k),self.assertRaises(ValueError):import_capture(sample_capture(kind=k))
    def test_warning(self):
        for k in ('gap','wall_jump','unreliable'):
            r=import_capture(sample_capture(kind=k),self.cert())
            self.assertTrue(r['summary']['warnings']);self.assertFalse(r['calibration_ready'])
    def test_no_fabricated_cert(self):
        c=self.cert();del c['orientation_uncertainty_deg']
        with self.assertRaises(ValueError):import_capture(sample_capture(),c)
    def test_import_to_pair(self):
        r=import_capture(sample_capture(),self.cert())
        self.assertEqual(r['certificate_status'],'externally_declared_not_independently_verified')
        self.assertFalse(r['calibration_ready'])
        s=r['pose_samples'][20]
        b=dict(schema_version=1,clock_record=r['clock_record'],pose_samples=r['pose_samples'],
               angular_rate_bound_deg_s=r['angular_rate_bound_deg_s'],
               reference=dict(session_id=s['session_id'],frame='camera_to_enu_true',source_kind='synthetic_independent_reference',
                              mono_ns=s['mono_ns'],event_uncertainty_ns='1000000',orientation_uncertainty_deg=.01,
                              quaternion_wxyz=[1,0,0,0]))
        self.assertEqual(validate_pair(b)['status'],'bounded_pair')
