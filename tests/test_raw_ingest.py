import unittest
import numpy as np
from astrotrack.raw_ingest import green_preview

class TestRawIngest(unittest.TestCase):
    def test_green_black(self):
        p=np.array([[0,1],[3,2]])
        a=np.tile(np.array([[700,110],[220,800]],dtype=np.uint16),(10,12))
        x,m=green_preview(a,p,'RGBG',[0,10,0,20],5)
        np.testing.assert_allclose(x,150);self.assertEqual(x.shape,(2,2))
        self.assertEqual(m['raw_xy_step'],10);self.assertEqual(m['raw_xy_origin'],[4.5,4.5])
    def test_input_unchanged(self):
        a=np.arange(400,dtype=np.uint16).reshape(20,20);b=a.copy()
        green_preview(a,np.array([[0,1],[3,2]]),'RGBG',[0]*4,5);np.testing.assert_equal(a,b)
    def test_invalid(self):
        with self.assertRaises(ValueError):green_preview(np.ones((20,20)),np.zeros((2,2),int),'RGBG',[0]*4,5)
