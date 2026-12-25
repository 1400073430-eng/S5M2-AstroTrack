import unittest
import numpy as np
from astrotrack.pose_record import synthetic,validate_pair,simulate,phone_rotation,wxyz
from scipy.spatial.transform import Rotation

class PoseRecordTests(unittest.TestCase):
    def test_magnetic_sign(self):
        r=Rotation.from_euler('z',7,degrees=True)
        a={'frame':'phone_to_enu','quaternion_wxyz':wxyz(r),'orientation_uncertainty_deg':0,
           'north_mode':'magnetic_uncorrected','declination_deg_east':7,'declination_uncertainty_deg':0}
        x,e=phone_rotation(a)
        np.testing.assert_allclose(x.as_matrix(),np.eye(3),atol=1e-12)
    def test_already_corrected(self):
        for c in ('true','magnetic','already_corrected','sign_flip'):
            a=simulate(c,0);self.assertEqual(a['status'],'bounded_pair');self.assertTrue(a['covered'])
    def test_invalid(self):
        for c in ('bad_quat','wrong_frame','duplicate_time','wrong_session','wrong_source','conflicting_declination'):
            self.assertEqual(simulate(c,0)['status'],'invalid')
    def test_unavailable(self):
        for c in ('gap','unknown_pose','unknown_reference','unknown_rate','wall_jump'):
            self.assertEqual(simulate(c,0)['status'],'unavailable')
    def test_rate_inconsistent(self):
        self.assertEqual(simulate('angular_jump',0)['status'],'inconsistent')
    def test_false_certificate(self):
        a=simulate('false_declination',0)
        self.assertEqual(a['status'],'bounded_pair');self.assertFalse(a['covered'])
