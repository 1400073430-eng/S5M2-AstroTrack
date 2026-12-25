import unittest
import numpy as np
from astrotrack.star_preprocess import preprocess,local_background

class TestStarPreprocess(unittest.TestCase):
    def test_plane(self):
        y,x=np.mgrid[:192,:256]
        a=100+.05*x+.1*y
        self.assertLess(np.max(abs(local_background(a)-a)),.001)
    def test_nondestructive(self):
        a=np.random.default_rng(1).normal(100,3,(192,192)).astype(np.float32)
        old=a.copy();b,d=preprocess(a)
        np.testing.assert_equal(a,old);self.assertIsNot(a,b);self.assertEqual(d['isolated_pixels'],0)
    def test_hot_and_stellar(self):
        y,x=np.mgrid[:192,:192]
        s=150*np.exp(-((x-70.1)**2+(y-70.4)**2)/(2*1.05**2))
        a=100+.1*x+s+np.random.default_rng(7).normal(0,2,x.shape)
        a[120,130]+=300
        b,d=preprocess(a)
        self.assertEqual(d['isolated_pixels'],1)
        self.assertLess(abs(b[120,130]),6)
        self.assertGreater(b[70,70],110)
    def test_broad_star(self):
        y,x=np.mgrid[:192,:192]
        a=100+40*np.exp(-((x-80)**2+(y-80)**2)/(2*2.5**2))+np.random.default_rng(9).normal(0,2,x.shape)
        b,d=preprocess(a);self.assertGreater(b[80,80],32);self.assertEqual(d['isolated_pixels'],0)
    def test_flat(self):
        b,d=preprocess(np.full((192,192),100.))
        self.assertEqual(d['isolated_pixels'],0);self.assertEqual(float(abs(b).max()),0)
    def test_invalid(self):
        with self.assertRaises(ValueError):preprocess(np.zeros((32,32)))
        with self.assertRaises(ValueError):preprocess(np.full((192,192),np.nan))
