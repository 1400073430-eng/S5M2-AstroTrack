import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from astrotrack.offline_chain import exact_wcs,digest,blind,exposure_stage
from astrotrack.blind_solve import project_catalog
class Chain(unittest.TestCase):
    def test_true_wcs(self):
        from astropy.coordinates import SkyCoord
        from astropy import units as u
        ra=np.array([83.,84.,82.]);dec=np.array([-5.,-4.,-6.]);p,g=project_catalog(ra,dec,83,-5,15,24)
        w=exact_wcs(83,-5,24,15);sky=SkyCoord(ra*u.deg,dec*u.deg,frame='fk5',equinox='J2000')
        q=np.column_stack(w.world_to_pixel(sky))
        self.assertTrue(np.allclose(p,q,atol=1e-6))
    def test_digest(self):self.assertNotEqual(digest(np.zeros((32,32))),digest(np.ones((32,32))))
    def test_blank(self):self.assertEqual(blind(dict(preview=np.zeros((100,100)),focal=24),[])['status'],'blocked')
    def test_preflight_fail_closed(self):
        from astrotrack.offline_chain import run_pipeline
        r,im,b=run_pipeline(dict(focal=24,ra=0,dec=0),[],1,{})
        self.assertNotIn('blind',r);self.assertIsNone(im);self.assertIsNone(b)
    def test_cached_digest_gate(self):
        from astrotrack.offline_chain import run_pipeline
        scene=dict(focal=24,ra=0,dec=0,preview=np.zeros((100,100)))
        flags=dict(tripod_fixed=True,ordinary_ibis_off=True,lens_ois_off=True,mode_exclusive=True,offline_only=True)
        r,im,b=run_pipeline(scene,[],1,flags,cached_blind=dict(status='candidate',frame_sha256='bad'))
        self.assertEqual(r['blind']['status'],'blocked');self.assertNotIn('pose',r)
    def test_search_radius_validation(self):
        from astrotrack.sequence_stack import process_sequence
        from scripts.run_sequence_stack import fixture
        im,v,r,_,_=fixture(17,"equal")
        with self.assertRaisesRegex(ValueError,"search radius"):process_sequence(im[:3],v[:3],r[:3],max_shift_px=1000.)
    def test_budget_blocks(self):
        p=dict(estimated=Rotation.identity(),bound=.04)
        r=exposure_stage(dict(focal=24),p,'no_exposure')
        self.assertEqual(r['status'],'blocked')
    def test_budget_uses_no_truth(self):
        p=dict(estimated=Rotation.identity(),bound=.04)
        r=exposure_stage(dict(focal=24),p)
        self.assertIn(r['status'],('conditional','blocked'))
