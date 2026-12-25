import unittest
from astrotrack.calibration_batch import make_batch,calibrate_batch,simulate
class BatchTests(unittest.TestCase):
    def test_normal(self):
        a=simulate('normal',6,0)
        self.assertTrue(all(x['mount_covered'] for x in a))
        self.assertEqual(a[0]['verdict'],'pass')
    def test_bad_groups(self):
        for k,s in (('cluster','unavailable'),('training_conflict','inconsistent'),('holdout_conflict','inconsistent'),
                    ('duplicate','invalid'),('remount','invalid'),('missing_certificate','unavailable')):
            with self.subTest(k=k):
                b,_=make_batch(k,0)
                self.assertEqual(calibrate_batch(b)['status'],s)
    def test_holdout_not_fit(self):
        b,_=make_batch('normal',0)
        r=calibrate_batch(b)
        b['holdout'].reverse()
        q=calibrate_batch(b)
        self.assertEqual(r['mount_quaternion_wxyz'],q['mount_quaternion_wxyz'])
    def test_common_bias(self):
        a=simulate('common_false_certificate',6,0)
        self.assertEqual(a[0]['status'],'conditional_calibration')
        self.assertFalse(a[0]['mount_covered'])
    def test_insufficient(self):
        b,_=make_batch('normal',0);b['holdout']=b['holdout'][:2]
        self.assertEqual(calibrate_batch(b)['status'],'unavailable')
    def test_latitude_required(self):
        b,_=make_batch('normal',0);del b['site_latitude_deg']
        self.assertEqual(calibrate_batch(b)['status'],'invalid')
