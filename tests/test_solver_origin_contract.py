import unittest
import numpy as np
from astrotrack.blind_solve import solve_local,solver_pixels

class SolverSpy:
    def solve(self,**kw):
        self.kw=kw
        return self
    def has_match(self):return False

class TestSolverOrigin(unittest.TestCase):
    def setUp(self):
        try:import astrometry
        except ImportError:self.skipTest('optional astrometry unavailable')
    def test_once(self):
        a=np.arange(24,dtype=float).reshape(12,2)
        s=SolverSpy()
        solve_local(s,a,500)
        np.testing.assert_equal(s.kw['stars'],a+1)
        np.testing.assert_equal(a,np.arange(24).reshape(12,2))
        self.assertIsNone(s.kw['position_hint'])
    def test_legacy(self):
        a=np.arange(24,dtype=float).reshape(12,2);s=SolverSpy()
        solve_local(s,a,500,solver_origin='zero')
        np.testing.assert_equal(s.kw['stars'],a)
    def test_invalid(self):
        with self.assertRaises(ValueError):solver_pixels(np.array([[1.,2.]]),'invalid')
