"""Regression checks for the 1.30 mm project radius, no live data."""
import math
import unittest
from unittest.mock import patch

import numpy as np

from astrotrack import joint_tracking as joint, runtime_limits
from astrotrack.field_profile import CHANNELS
from scripts import m69_focal as sweep
from scripts.m69_summary import bounds, index


class RadiusComparison(unittest.TestCase):
    def test_coverage_and_nonbinding(self):
        jobs = sweep.cases()
        self.assertEqual(len(set(jobs)),264)
        self.assertEqual(len({j[0] for j in jobs}),15)
        self.assertEqual(len({j[1] for j in jobs}),32)
        self.assertEqual({j[2] for j in jobs},{"M31","M42"})
        self.assertEqual({j[3] for j in jobs},{90,180})
        for mm in {j[1] for j in jobs}:
            x,y,_ = joint.travel_limits(dict(focal=mm),joint.DEFAULT)["linked"]
            self.assertLess(math.hypot(x,y)+1,1300)
        result=bounds()
        self.assertLess(result["rectangle_plus_error_um"],1110)
        self.assertLess(result["boot_plus_error_um"],850)
        with self.assertRaises(ValueError):
            index([],1300)

    def test_old_control_is_scoped(self):
        def limits(*args):
            return (joint.MAX_TRANSLATION_UM,runtime_limits.MAX_TRANSLATION_UM)
        with patch.object(sweep,"trial",limits):
            self.assertEqual(sweep.one(None,1500),(1500,)*2)
            self.assertEqual(sweep.one(None),(1300,)*2)
            with self.assertRaises(ValueError):
                sweep.one(None,1700)
        with patch.object(sweep,"trial",side_effect=RuntimeError):
            with self.assertRaises(RuntimeError):
                sweep.one(None,1500)
        self.assertEqual(limits(),(1300,)*2)

    def test_wider_circle_may_bind(self):
        # No BOOT scenario here. A constant pose removes time and servo effects.
        p = np.array([[901.,941.,0.]]*2)
        m = joint.Motion(np.array([0.,1.]),p@CHANNELS.T)
        r = joint.envelope(dict(focal=100),m,22700,0)
        self.assertLess(r["max_axis_fraction"],1)
        self.assertLess(r["radius_required_um"],22700)
        self.assertGreater(r["translation_fraction"],1)
        self.assertLess(r["peak_translation_um"],1500)
        caps = runtime_limits.constant_intervals(m,[907,949,500])
        self.assertEqual(runtime_limits.check_trace(m,caps)["axes_at_first_failure"],["radial_um"])
        with patch.object(runtime_limits,"MAX_TRANSLATION_UM",1500):
            self.assertEqual(runtime_limits.check_trace(m,caps)["status"],"within_supplied_limits")

    def test_zero_and_tolerance_count_once(self):
        m = joint.Motion(np.array([0.,1.]),np.zeros((2,3)))
        r = sweep.compare(dict(focal=70),m)
        self.assertAlmostEqual(r["margin_1500_um"]-r["margin_1300_um"],200)
        self.assertAlmostEqual(r["radial_reserved_um"],bounds()["radial_error_um"])
        m.channels[0] = np.array([650.,0.,0.])@CHANNELS.T
        with self.assertRaises(ValueError):
            sweep.compare(dict(focal=70),m)
