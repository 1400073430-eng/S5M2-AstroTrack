import unittest
import numpy as np
from astrotrack.multiscale_detection import detect_multiscale,kernel,BANK
from astrotrack.plate_quality import render_quality

class TestMultiscale(unittest.TestCase):
    def test_l2_normalized(self):
        for p in BANK:self.assertAlmostEqual(float(np.sum(kernel(*p)**2)),1,places=5)
    def test_center(self):
        xy=np.array([[39.3,40.2]])
        img=render_quality(xy,np.array([7.]),17,'trail12',80,80)
        stars=detect_multiscale(img)
        self.assertLess(np.linalg.norm(stars[0]-xy[0]),1.)
    def test_blank(self):
        img=render_quality(np.empty((0,2)),np.empty(0),8,'blank',128,128)
        self.assertEqual(len(detect_multiscale(img)),0)
    def test_constant_and_bad(self):
        self.assertEqual(len(detect_multiscale(np.ones((50,50)))),0)
        with self.assertRaises(ValueError):detect_multiscale(np.full((50,50),np.nan))
    def test_cap(self):
        xy=np.array([[25.,25.],[46.,44.],[63.,63.]])
        img=render_quality(xy,np.array([7.,7.,7.]),10,'clean',90,90)
        self.assertEqual(len(detect_multiscale(img,max_stars=2)),2)
    def test_deterministic(self):
        img=render_quality(np.array([[40.,40.]]),np.array([8.]),3,'defocus',80,80)
        np.testing.assert_equal(detect_multiscale(img),detect_multiscale(img))
