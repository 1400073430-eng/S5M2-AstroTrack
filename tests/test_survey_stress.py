import unittest
import numpy as np
from astrotrack.survey_stress import transform,reference_compare,dual_gate
class SurveyStress(unittest.TestCase):
    def setUp(self):self.img=np.arange(80*120,dtype=np.float32).reshape(80,120)
    def test_crop(self):
        a,m=transform(self.img,'crop75')
        self.assertEqual(m,dict(x0=15,y0=10,bin=1))
        self.assertEqual(a[0,0],self.img[10,15])
    def test_bin_center(self):
        a,m=transform(self.img,'bin2')
        self.assertEqual(m['bin'],2);self.assertAlmostEqual(a[0,0],self.img[:2,:2].mean())
    def test_offcenter(self):
        a,m=transform(self.img,'offcenter50')
        self.assertEqual(a.shape,(40,60));self.assertEqual(a[0,0],self.img[16,12])
    def test_gradient_correction(self):
        a,_=transform(self.img,"gradient_corrected")
        self.assertLess(np.ptp(np.median(a,axis=0)),1e-3)
    def test_blank(self):
        a,_=transform(self.img,'blank');self.assertEqual(np.ptp(a),0)
    def test_determinism(self):
        a,_=transform(self.img,'blur_noise');b,_=transform(self.img,'blur_noise')
        self.assertTrue(np.array_equal(a,b))
    def test_invalid(self):
        with self.assertRaises(ValueError):transform(self.img,'not_known')
    def wcs(self):
        from astropy.wcs import WCS
        w=WCS(naxis=2);w.wcs.crpix=[60.5,40.5];w.wcs.crval=[80.,20.];w.wcs.cd=np.array([[-.01,0],[0,.01]]);w.wcs.ctype=['RA---TAN','DEC--TAN']
        return w
    def test_crop_wcs(self):
        r=self.wcs();c=self.wcs();c.wcs.crpix-=np.array([15,10])
        e=reference_compare(c,r,90,60,dict(x0=15,y0=10,bin=1))
        self.assertLess(e['p90_px'],1e-8)
    def test_bin_wcs(self):
        r=self.wcs();c=self.wcs();c.wcs.crpix=(r.wcs.crpix+.5)/2;c.wcs.cd=r.wcs.cd*2
        e=reference_compare(c,r,60,40,dict(x0=0,y0=0,bin=2))
        self.assertLess(e['p90_px'],1e-8)
    def test_dual(self):
        w=self.wcs();row=dict(candidate_wcs=dict(w.to_header().items()),width=120,height=80)
        self.assertEqual(dual_gate(row,row)[0],'agree_candidate')
        w.wcs.crpix[0]+=5
        self.assertEqual(dual_gate(row,dict(row,candidate_wcs=dict(w.to_header().items())))[0],'reject')
        self.assertEqual(dual_gate(row,{})[0],'unavailable')
