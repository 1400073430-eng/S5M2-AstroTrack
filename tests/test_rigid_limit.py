import unittest
import numpy as np
from astrotrack.rigid_limit import pair_trail_lower,roi_grid,evaluate,minimax,sensor_coordinates
from astrotrack.optimize import apply
class Limit(unittest.TestCase):
    def test_rigid_pair_zero(self):
        p=roi_grid(24,.5,5)
        self.assertLess(pair_trail_lower(p,apply(p,[20,30],.5)),1e-10)
    def test_scale_lower(self):
        p=np.array([[-1.,0.],[1.,0.]])
        self.assertAlmostEqual(pair_trail_lower(p,p*2),1.)
    def test_pose_independent(self):
        p=np.array([[-1.,0.],[1.,0.],[0.,1.]])
        q=p*1.7
        a=apply(p,[2,3],.9);b=apply(q,[4,-2],-.7)
        self.assertAlmostEqual(pair_trail_lower(a,b),pair_trail_lower(p,q))
        self.assertGreaterEqual(max(np.linalg.norm(a-b,axis=1)),pair_trail_lower(a,b))
    def test_inverse(self):
        p=roi_grid(24,.5,3); q=apply(p,[20,30],.1)
        self.assertTrue(np.allclose(sensor_coordinates(q[None,:,:],np.array([[20,30]]),np.array([.1]))[0],p))
    def test_exact_minimax_rigid(self):
        p=roi_grid(24,.5,5);q=apply(p,[25,-12],.002)
        tr,a=minimax(p,q)
        self.assertLess(np.max(np.linalg.norm(apply(p,tr,a)-q,axis=1)),1e-8)
    def test_pole(self):
        r=evaluate(24,90,60,.5,dt=2,ncheck=10)
        self.assertLess(r['geometry_lower_px'],1e-8)
        self.assertLess(r['methods']['midpoint_ls']['center_sample_bound_px'],1e-7)
    def test_bound_for_all_methods(self):
        r=evaluate(24,0,60,.5,dt=2,ncheck=10)
        for m in r['methods'].values():self.assertGreaterEqual(m['center_sample_bound_px']+1e-7,r['geometry_lower_px'])
    def test_roi(self):
        a=evaluate(24,0,60,.25,dt=2,ncheck=10);b=evaluate(24,0,60,.5,dt=2,ncheck=10)
        self.assertLess(a['geometry_lower_px'],b['geometry_lower_px'])
    def test_symmetric_demand(self):
        a=evaluate(24,0,60,.5,dt=2,ncheck=10)
        self.assertLess(a['methods']['midpoint_ls']['max_radial_mm'],a['methods']['start_ls']['max_radial_mm'])
