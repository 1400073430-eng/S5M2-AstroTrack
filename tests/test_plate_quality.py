import unittest
import numpy as np
from astrotrack.plate_quality import render_quality,match_detection,PROFILES

class TestQuality(unittest.TestCase):
    def test_flux_invariant(self):
        xy=np.array([[40.2,40.7]]);mag=np.array([10.])
        ref=None
        for q in ('clean','defocus','trail4','trail12'):
            image=render_quality(xy,mag,8,q,80,80)
            noise=render_quality(np.empty((0,2)),np.empty(0),8,q,80,80)
            signal=image-noise
            if ref is None:ref=signal.sum()
            self.assertAlmostEqual(signal.sum()/ref,1,places=5)
            yy,xx=np.indices(signal.shape)
            self.assertLess(abs((signal*xx).sum()/signal.sum()-xy[0,0]),.001)
            self.assertLess(abs((signal*yy).sum()/signal.sum()-xy[0,1]),.001)
    def test_blank(self):
        a=render_quality(np.array([[40.,40.]]),np.array([5.]),2,'blank',80,80)
        b=render_quality(np.empty((0,2)),np.empty(0),2,'blank',80,80)
        np.testing.assert_equal(a,b)
    def test_weak_flux(self):
        xy=np.array([[40.,40.]]);m=np.array([10.])
        a=render_quality(xy,m,9,'clean',80,80);b=render_quality(xy,m,9,'weak',80,80)
        n=render_quality(np.empty((0,2)),np.empty(0),9,'clean',80,80)
        self.assertAlmostEqual((b-n).sum()/(a-n).sum(),.2,places=5)
    def test_unique(self):
        stars=np.array([[0.,0.],[.1,0.],[8.,8.]])
        self.assertEqual(match_detection(stars,np.array([[0.,0.]])),(1,0.))
        self.assertEqual(match_detection(stars,np.empty((0,2))),(0,None))
    def test_edge(self):
        a=render_quality(np.array([[1.,1.],[78.,78.]]),np.array([8.,8.]),4,'trail12',80,80)
        self.assertTrue(np.isfinite(a).all())
    def test_repeatability(self):
        a=render_quality(np.array([[40.,40.]]),np.array([9.]),3,'trail4',80,80)
        np.testing.assert_equal(a,render_quality(np.array([[40.,40.]]),np.array([9.]),3,'trail4',80,80))
