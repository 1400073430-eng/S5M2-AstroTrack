import unittest
from astrotrack.camera_pose_readonly import metadata_candidate,live_level_candidate
class TestCameraPoseReadOnly(unittest.TestCase):
    def test_raw(self):
        d={'IFD0:Main:Model':'DC-S5M2','IFD0:Doc1:Model':'DC-S5M2','Panasonic:Doc1:RollAngle':1.2,'Panasonic:Doc1:PitchAngle':3.5,'Panasonic:Doc1:AccelerometerX':-8,'Panasonic:Doc1:AccelerometerY':11,'Panasonic:Doc1:AccelerometerZ':292,'GPS:Main:GPSLatitude':1}
        r=metadata_candidate(d,'.RW2');self.assertEqual(r['status'],'metadata_candidate');self.assertEqual(r['accelerometer_xyz_counts'],[-8,11,292])
        self.assertIsNone(r['orientation_uncertainty_deg']);self.assertIsNone(r['exposure_sample_time_ns']);self.assertIsNone(r['absolute_heading_deg'])
    def test_bad_model(self):
        self.assertEqual(metadata_candidate({'IFD0:Main:Model':'DC-S5M2X'},'.RW2')['status'],'unsupported_model')
    def test_missing_tags(self):
        self.assertEqual(metadata_candidate({'IFD0:Main:Model':'DC-S5M2','IFD0:Doc1:Model':'DC-S5M2'},'.RW2')['status'],'unavailable')
    def test_jpeg(self):
        d={'IFD0:Main:Model':'DC-S5M2','Panasonic:Main:RollAngle':1,'Panasonic:Main:PitchAngle':2}
        self.assertEqual(metadata_candidate(d,'.jpg')['status'],'metadata_candidate')
    def test_live(self):
        d={'sdk_return_ok':True,'level_size_bytes':4,'roll_tenth_deg':12,'pitch_tenth_deg':-35}
        r=live_level_candidate(d);self.assertEqual(r['pitch_deg_lens_down'],-3.5);self.assertIsNone(r['absolute_heading_deg']);self.assertIsNone(r['orientation_uncertainty_deg'])
    def test_live_absent(self):self.assertEqual(live_level_candidate({'sdk_return_ok':True,'level_size_bytes':0})['status'],'unavailable')
    def test_live_invalid(self):self.assertEqual(live_level_candidate({'sdk_return_ok':True,'level_size_bytes':4,'roll_tenth_deg':901,'pitch_tenth_deg':0})['status'],'invalid')
