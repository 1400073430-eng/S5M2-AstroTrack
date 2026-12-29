import unittest

import numpy as np

from scripts.m72_sky import (POSES,PROFILES,orient,pointing,visibility,fixture,estimate,
                             test as screen_case)
from scripts.m72_roll import jobs
from scripts.run_sensor_preshot_fusion import pole,local_axis


class SkyTests(unittest.TestCase):
    def test_enu_hour_sign_and_axis(self):
        for _,lat,dec,ha,roll in POSES:
            rot,az,alt=pointing(lat,dec,ha,roll)
            np.testing.assert_allclose(rot.apply(local_axis(dec,roll)),pole(lat),atol=2e-14)
            self.assertAlmostEqual(np.sin(np.radians(alt)),rot.apply([0,0,1])[2],places=12)
        self.assertAlmostEqual(pointing(0,0,-3,0)[1],90.)
        self.assertAlmostEqual(pointing(0,0,3,0)[1],270.)
        self.assertIsNone(pointing(35,35,0,30)[1])
        np.testing.assert_allclose(pointing(5,15,3,-90)[0].as_matrix(),
                                   pointing(5,15,3,270)[0].as_matrix(),atol=1e-14)

    def test_gate(self):
        self.assertEqual(visibility(-1,8),"below_or_horizon")
        self.assertEqual(visibility(0,8),"below_or_horizon")
        self.assertEqual(visibility(4.99,4),"very_low")
        self.assertEqual(visibility(8,8),"partial_field")
        self.assertEqual(visibility(8.01,8),"clear")
        for v in ([90,0,12.1,0],[0,91,0,0],[float("nan"),0,1,0]):
            with self.assertRaises(ValueError):
                pointing(*v)

    def test_singularities(self):
        for j in (10,11):
            result=screen_case((0,j))
            self.assertEqual(result["reason"],"pole_parameter_singularity")
            self.assertNotIn("seconds",result)

    def test_sensor_and_star_corruption(self):
        for mode,reason in [("clock","independent_clock_required"),("tripod","tripod_not_verified"),
                             ("mount","invalid_mount"),("focal","unverified_lens"),
                             ("stars","insufficient_detections"),("pixels","bad_centroid")]:
            data,lens,_=fixture(*orient(0,1))
            if mode=="clock": data["clock_verified"]=False
            if mode=="tripod": data["static_sequence"]=False
            if mode=="mount": data["camera_to_phone"]["calibration_valid"]=False
            if mode=="focal": data["lens_verified"]=False
            if mode=="stars": data["frames"][-1]["stars"]=data["frames"][-1]["stars"][:29]
            if mode=="pixels": data["frames"][0]["stars"][0][0]=float("nan")
            with self.subTest(mode=mode),self.assertRaisesRegex(ValueError,reason):
                estimate(lens,data)

    def test_coverage(self):
        self.assertEqual(len({(p["model"],p["focal"]) for p in PROFILES}),66)
        self.assertEqual(len(set(jobs())),6*2*3*12)
        self.assertEqual(len({p[0] for p in POSES}),24)
