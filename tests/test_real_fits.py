import tempfile,unittest
from pathlib import Path
import numpy as np
from astrotrack.real_fits import read_fits,compare_wcs,solver_pixels

class TestRealFits(unittest.TestCase):
    def setUp(self):
        try:
            from astropy.wcs import WCS
            from astropy.io import fits
        except ImportError:self.skipTest('optional astropy unavailable')
        self.fits=fits
        self.w=WCS(naxis=2);self.w.wcs.crpix=[64.5,64.5];self.w.wcs.crval=[150,20]
        self.w.wcs.ctype=['RA---TAN','DEC--TAN'];self.w.wcs.cd=np.array([[-.003,0],[0,.003]])
    def test_identical(self):
        r=compare_wcs(self.w,self.w,128,128)
        self.assertLess(r['pixel_max'],1e-7);self.assertLess(r['angular_max_arcsec'],1e-7)
    def test_shift(self):
        b=self.w.deepcopy();b.wcs.crpix[0]+=3
        r=compare_wcs(b,self.w,128,128);self.assertAlmostEqual(r['pixel_p90'],3,places=5)
    def test_read(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'x.fits';self.fits.writeto(p,np.ones((128,128)),self.w.to_header())
            data,w,s=read_fits(p);self.assertEqual(data.shape,(128,128));self.assertTrue(w.has_celestial)
    def test_invalid_data(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'x.fits';self.fits.writeto(p,np.full((128,128),np.nan),self.w.to_header())
            with self.assertRaises(ValueError):read_fits(p)
    def test_missing_wcs(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'x.fits';self.fits.writeto(p,np.ones((128,128)))
            with self.assertRaises(ValueError):read_fits(p)
    def test_solver_origin(self):
        a=np.array([[0.,0.],[2.5,3.25]])
        np.testing.assert_equal(solver_pixels(a,'fits'),[[1.,1.],[3.5,4.25]])
        np.testing.assert_equal(solver_pixels(a,'zero'),a)
        np.testing.assert_equal(a,[[0.,0.],[2.5,3.25]])
        with self.assertRaises(ValueError):solver_pixels(a,'unknown')
