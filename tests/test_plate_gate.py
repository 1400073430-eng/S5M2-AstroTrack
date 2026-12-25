import unittest
import numpy as np
from astrotrack.plate_gate import coverage,choose,grid_agreement

class TestPlateGate(unittest.TestCase):
    def setUp(self):
        try:from astropy.wcs import WCS
        except ImportError:self.skipTest('optional astropy unavailable')
        self.w=WCS(naxis=2);self.w.wcs.crpix=[600.5,400.5];self.w.wcs.crval=[150,20]
        self.w.wcs.ctype=['RA---TAN','DEC--TAN'];self.w.wcs.cd=np.array([[-.003,0],[0,.003]])
        self.good={'eligible':True};self.bad={'eligible':False}
    def test_agreement(self):
        self.assertLess(grid_agreement(self.w,self.w),1e-7)
        self.assertEqual(choose(self.good,self.good,self.w,self.w)[0],'dual_baseline')
    def test_shift_conflict(self):
        b=self.w.deepcopy();b.wcs.crpix[0]+=2
        self.assertEqual(choose(self.good,self.good,self.w,b)[0],'conflict')
        self.assertIsNone(choose(self.good,self.good,self.w,b)[1])
    def test_single(self):
        self.assertEqual(choose(self.good,self.bad,self.w,None)[0],'single_baseline')
        self.assertEqual(choose(self.bad,self.good,None,self.w)[0],'single_multiscale')
    def test_reject(self):
        self.assertEqual(choose(self.bad,self.bad,None,None),('no_eligible',None,None))
    def test_coverage(self):
        self.assertEqual(coverage(np.empty((0,2))),(0.,0))
        a,q=coverage(np.array([[10,10],[1190,10],[1190,790],[10,790]]))
        self.assertGreater(a,.8);self.assertEqual(q,4)
        a,q=coverage(np.array([[10,10],[20,20],[30,30]]))
        self.assertLess(a,.01);self.assertEqual(q,1)
