import unittest
import numpy as np
from astrotrack.certified_planner import plan_record,projected_perturbation
from scripts.run_certified_planner import bundle,faults,independent
class Certified(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.b=bundle('tight',24,5,6)
    def test_normal(self):
        r=plan_record(self.b,dt=.025)
        self.assertIn(r['status'],('conditional_pass','conditional_reject'))
        self.assertIsNone(r['real_camera_maximum_s'])
        self.assertEqual(r['range_status'],'unknown')
    def test_frame(self):self.assertEqual(plan_record(faults(self.b,'wcs_digest'))['status'],'unavailable')
    def test_midpoint(self):self.assertEqual(plan_record(faults(self.b,'wcs_stale'))['status'],'unavailable')
    def test_missing_wcs(self):self.assertEqual(plan_record(faults(self.b,'wcs_uncertified'))['status'],'unavailable')
    def test_execution(self):self.assertEqual(plan_record(faults(self.b,'exec_uncertified'))['status'],'unavailable')
    def test_missing_distortion(self):self.assertEqual(plan_record(faults(self.b,'unknown_spatial'))['status'],'unavailable')
    def test_scale(self):self.assertEqual(plan_record(faults(self.b,'wcs_scale'))['status'],'unavailable')
    def test_row(self):self.assertEqual(plan_record(faults(self.b,'row_unknown'))['status'],'unavailable')
    def test_pose_conflict(self):self.assertEqual(plan_record(faults(self.b,'pose_conflict'))['status'],'unavailable')
    def test_projection_zero(self):
        a=projected_perturbation(24,.5,60,0,0,0)
        self.assertEqual(a['pose_displacement_px'],0);self.assertEqual(a['focal_displacement_px'],0)
    def test_independent(self):
        for k in (24,500):
            for seed in (12,27,42):
                self.assertTrue(independent(seed,k,1.,60,'moderate')['covered'])
    def test_refinement(self):
        a=plan_record(self.b,dt=.05);b=plan_record(self.b,dt=.025)
        self.assertLess(b['time_grid_margin_px'],a['time_grid_margin_px'])
        self.assertGreaterEqual(a['joint_px'],b['joint_px']-1e-6)
