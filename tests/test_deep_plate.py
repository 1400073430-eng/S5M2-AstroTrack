import unittest
import numpy as np
from astrotrack.deep_plate import decode_native_xyz
from astrotrack.blind_solve import detect,render
class DeepPlateTests(unittest.TestCase):
    def test_native_format(self):
        s=2**31-1
        limits=np.array([-1,-1,-1,1,1,1,s],dtype='<f8')
        raw=np.array([[s*2,s,s],[s,s*2,s]],dtype='<u4')
        np.testing.assert_allclose(decode_native_xyz(raw.tobytes(),limits.tobytes(),2),[[1,0,0],[0,1,0]],atol=1e-12)
    def test_invalid_norm_or_size(self):
        limits=np.array([-1,-1,-1,1,1,1,2**31-1],dtype='<f8')
        raw=np.zeros((1,3),dtype='<u4')
        with self.assertRaises(ValueError):decode_native_xyz(raw.tobytes(),limits.tobytes(),1)
        with self.assertRaises(ValueError):decode_native_xyz(raw.tobytes(),limits.tobytes(),2)
    def test_deeper_exposure_fixture(self):
        p=np.array([[300.25,200.4],[600.6,400.3],[900.7,500.8]])
        mag=np.array([9.5,10.,10.5])
        self.assertEqual(len(detect(render(p,mag,0,stellar_mag_reference=10))),3)
        self.assertEqual(len(detect(render(p,mag,0))),0)
