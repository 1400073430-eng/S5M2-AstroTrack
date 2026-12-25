import math,unittest
import numpy as np
from astrotrack.model import *

class Tests(unittest.TestCase):
    def test_basis(self):
        for d in (-90,-45,0,45,90):
            for p in (False,True):
                b=basis(d,p)
                np.testing.assert_allclose(b.T@b,np.eye(3),atol=1e-15)
                self.assertAlmostEqual(np.linalg.det(b),1)
    def test_zero(self):
        for d in (0,45,75,90):
            p=samples(24,False)
            np.testing.assert_allclose(project_motion(p,0,d,24),p,atol=1e-10)
    def test_equator(self):
        p=project_motion([[0,0]],60,0,24)[0]
        self.assertAlmostEqual(p[0]*PIXEL_UM,105.0078,places=2)
        self.assertAlmostEqual(p[1],0)
    def test_reverse(self):
        p=samples(20,True)
        q=project_motion(p,60,45,20,True)
        np.testing.assert_allclose(project_motion(q,-60,45,20,True),p,atol=1e-9)
    def test_pole(self):
        p=samples(24,False)
        q=project_motion(p,60,90,24)
        t,angle,res=fit_rigid(p,q)
        self.assertAlmostEqual(abs(angle),OMEGA*60,places=12)
        self.assertLess(np.max(np.abs(res)),1e-10)
        self.assertAlmostEqual(np.linalg.norm(q[0]-p[0]),15.7755,places=2)
    def test_oracle(self):
        for d in (-75,0,45,75,90):
            for f in (20,24):
                for pr in (False,True):
                    p=samples(f,pr)
                    np.testing.assert_allclose(project_motion(p,120,d,f,pr),spherical_oracle(p,120,d,f,pr),atol=1e-8)
    def test_landscape_portrait(self):
        p=np.array([[100.,300.],[-200.,100.]])
        q=project_motion(p,60,45,24)
        pp=np.column_stack((p[:,1],-p[:,0]))
        np.testing.assert_allclose(project_motion(pp,60,45,24,True),np.column_stack((q[:,1],-q[:,0])),atol=1e-10)
    def test_invalid(self):
        for f in (0,-1,float('nan')):
            with self.assertRaises(ValueError): geometry(f)
        with self.assertRaises(ValueError): basis(91)
        with self.assertRaises(ValueError): project_motion([[float('nan'),0]],0,0,24)
    def test_rigid(self):
        p=samples(24,False)
        q=p+np.array([1.,-3.])
        t,a,r=fit_rigid(p,q)
        np.testing.assert_allclose(t,[1,-3],atol=1e-12)
        self.assertLess(np.max(abs(r)),1e-10)
if __name__=="__main__": unittest.main()
