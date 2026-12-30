"""Independent invariants for non-rigid field correction and single-image PSF tests."""
import unittest
import numpy as np
from astrotrack.field_stabilization import (tracks,register_points,stack_region,interpolate,
    restore_patch, motion_transfer, lucy_patch, count_for_field)
from astrotrack.joint_tracking import Motion, CHANNELS, GEOMETRIES
from scripts.m70_rigid_bound import pair_bound
from scripts.m70_segments import partition, schedule
from scripts.m70_pixels import star


class FieldTests(unittest.TestCase):
    def setUp(self):
        self.lens=dict(abc=[.008,-.006,.02],focal=50,field_reserve_px=.04)
        self.z=[41.2,75,.002,1.06]
        self.ref=np.array([[0.,0.],[-2500.,1300.],[2920.,-1900.],[900.,-1100.]])
        self.motion=Motion(np.array([0.,5.,16.]),np.array([[-12.,40.,.002],[0.,8.,.0015],
                                              [13.,-23.,-.0004]])@CHANNELS.T)

    def test_distorted_field_round_trip_with_preload(self):
        for g in GEOMETRIES:
            times=[0.,.15,2.,5.,13.1,16.]
            p=tracks(self.ref,times,self.lens,self.z,self.motion,span=g)
            for mid,a in zip(times,p):
                q=register_points(a,mid,self.lens,self.z,self.motion,span=g)
                np.testing.assert_allclose(self.ref,q,rtol=0,atol=2e-8)

    def test_rigid_and_nonrigid_lower_bounds(self):
        q=np.array([[0.,0.],[4.,0.],[8.,0.]])
        rot=q@np.array([[0.,1.],[-1.,0.]])+[10.,5.]
        self.assertAlmostEqual(pair_bound(q,rot,1)[0],0.)
        end=q.copy()
        end[2]+=np.array([3.,0.])
        self.assertEqual(pair_bound(q,end,1)[0],2.5)
        end[1,0]-=3.
        self.assertEqual(pair_bound(q,end,1)[0],3.)

    def test_partition_covers_same_integration(self):
        mid,ts=partition(self.motion,7)
        self.assertAlmostEqual(sum(np.ptp(v) for v in ts),16.)
        self.assertTrue(np.isin(self.motion.t,np.concatenate(ts)).all())
        for m,t in zip(mid,ts):
            self.assertLessEqual(float(np.diff(t).max()),.125+1e-10)
            self.assertAlmostEqual(m,(t[0]+t[-1])/2)
        for n in (0,2.5,-1):
            with self.assertRaises(ValueError):
                partition(self.motion,n)

    def test_no_extrapolation_or_missing_coverage(self):
        for time in ([16.01],[np.nan],[-.01],[]):
            with self.assertRaises(ValueError):
                interpolate(self.motion,time)
        with self.assertRaises(ValueError):
            count_for_field(self.lens,self.z,self.motion,0)
        with self.assertRaises(ValueError):
            schedule(dict(self.lens,field_reserve_px=.5),self.z,self.motion)
        frames=[np.ones((13,13)),np.ones((13,13))*3]
        coordinates=np.stack(np.meshgrid(np.arange(-2,3),np.arange(-2,3)),axis=-1)
        np.testing.assert_allclose(stack_region(frames,[(-6,-6)]*2,[0.,.001],coordinates,
                                     self.lens,self.z,self.motion),2.,rtol=1e-10)
        with self.assertRaises(ValueError):
            stack_region(frames,[(0.,0.)]*2,[0.,.001],coordinates,self.lens,self.z,self.motion)

    def test_flux_and_direction(self):
        a=star([[.1,-.3]])
        self.assertAlmostEqual(a.sum(),1)
        k=np.column_stack((np.linspace(-2.,2.,30),np.zeros(30)))
        self.assertAlmostEqual(motion_transfer(a.shape,k)[0,0].real,1)
        base=np.ones_like(a)
        np.testing.assert_allclose(restore_patch(base,k),1.,atol=1e-9)
        np.testing.assert_allclose(lucy_patch(base,k,.04),1.,atol=1e-9)
        ideal=star([[0.,0.]])
        blurred=star(k)
        for cleaned in (restore_patch(blurred,k),lucy_patch(blurred,k,0.)):
            self.assertLess(np.linalg.norm(cleaned-ideal),np.linalg.norm(blurred-ideal))
        for invalid in ([],[[np.nan,0]],[[0,99]]):
            with self.assertRaises(ValueError):
                restore_patch(base,invalid)
            with self.assertRaises(ValueError):
                lucy_patch(base,invalid,.04)
