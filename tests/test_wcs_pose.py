import importlib.util
import unittest
import numpy as np
from astrotrack.wcs_pose import ray_frame,enu,adapt,synthetic_header
from astrotrack.pose_record import quat
class RayTests(unittest.TestCase):
    def test_axes(self):
        r=np.array([[0,0,1],[.001,0,1],[-.001,0,1],[0,.001,1],[0,-.001,1]])
        m,_,p=ray_frame(r)
        np.testing.assert_allclose(m,np.eye(3),atol=1e-12)
        self.assertGreater(p,0)
    def test_mirror(self):
        r=np.array([[0,0,1],[-.001,0,1],[.001,0,1],[0,.001,1],[0,-.001,1]])
        with self.assertRaisesRegex(ValueError,'mirrored'):ray_frame(r)

@unittest.skipUnless(importlib.util.find_spec('astropy'),'optional Astropy not installed')
class WcsTests(unittest.TestCase):
    def test_normal(self):
        a,z,_=synthetic_header('normal',0);r=adapt(a)
        self.assertEqual(r['status'],'pose_candidate',r)
        self.assertIsNone(r['reference']['orientation_uncertainty_deg'])
        np.testing.assert_allclose(quat(r['reference']['quaternion_wxyz']).as_matrix()[:,2],z,atol=1e-6)
    def test_faults(self):
        for k,s in (('mirror','invalid'),('shear','invalid'),('low_altitude','unavailable'),('wrong_layout','invalid'),('wrong_frame','invalid'),('missing_clock','unavailable')):
            with self.subTest(k=k):
                a,_,_=synthetic_header(k,0)
                self.assertEqual(adapt(a)['status'],s)
    def test_certificate_not_inferred(self):
        a,_,_=synthetic_header('normal',1);a['combined_orientation_certificate']={'bound_deg':.1}
        self.assertEqual(adapt(a)['status'],'invalid')
    def test_explicit_fk5_j2000(self):
        a,_,_=synthetic_header('normal',0)
        a['wcs_header']['RADESYS']='FK5'
        a['wcs_header']['EQUINOX']=2000.
        self.assertEqual(adapt(a)['status'],'pose_candidate')
    def test_solved_fk5_fixture(self):
        import json
        from pathlib import Path
        a=json.loads(Path('evidence/M2-08-wcs-to-pose.json').read_text())['input']
        r=adapt(a)
        self.assertEqual(r['status'],'pose_candidate')
        self.assertIsNone(r['reference']['orientation_uncertainty_deg'])
