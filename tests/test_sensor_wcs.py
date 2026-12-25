import unittest
import numpy as np
from astrotrack.sensor_wcs import validate_mapping,preview_to_full,full_to_preview,lift_wcs,pose_input

def info(step=10):
    return dict(preview_wh=[6000//step,4000//step],raw_visible_wh=[6008,4008],
       mapping=dict(raw_full_wh=[6040,4020],raw_visible_origin_full_xy=[16,6],raw_crop_wh=[6000//step*step,4000//step*step],
         raw_xy_step=step,raw_xy_origin=[(step-1)/2]*2,raw_xy_origin_full=[16+(step-1)/2,6+(step-1)/2],
         axis_layout='raw_x_right_y_down',orientation_applied=False))

class TestSensorWCS(unittest.TestCase):
    def setUp(self):
        try:from astropy.wcs import WCS,Sip
        except ImportError:self.skipTest('optional astropy unavailable')
        self.w=WCS(naxis=2);self.w.wcs.crpix=[300.5,200.5];self.w.wcs.crval=[150,20]
        self.w.wcs.ctype=['RA---TAN-SIP','DEC--TAN-SIP'];self.w.wcs.cd=np.array([[-.003,0.0002],[.0002,.003]])
        a=np.zeros((3,3));b=np.zeros((3,3));a[2,0]=1e-6;b[0,2]=-2e-6
        self.w.sip=Sip(a,b,None,None,self.w.wcs.crpix);self.w.pixel_shape=(600,400)
    def test_mapping(self):
        a=np.array([[0,0],[599,399],[123.25,45.75]])
        f=preview_to_full(a,info());np.testing.assert_allclose(f[0],[20.5,10.5]);np.testing.assert_allclose(full_to_preview(f,info()),a)
    def test_sip(self):
        w=lift_wcs(self.w,info());p=np.array([[0.,0.],[299.5,199.5],[599.,399.]])
        f=preview_to_full(p,info())
        self.assertLess(max(w.pixel_to_world(*f.T).separation(self.w.pixel_to_world(*p.T)).arcsec),1e-7)
        np.testing.assert_allclose(w.world_to_pixel(self.w.pixel_to_world(*p.T)),f.T,atol=1e-4)
    def test_bad_mapping(self):
        x=info();x['mapping']['orientation_applied']=True
        with self.assertRaises(ValueError):validate_mapping(x)
        x=info();x['mapping']['raw_xy_origin_full']=[0,0]
        with self.assertRaises(ValueError):validate_mapping(x)
    def test_wcs_shape(self):
        with self.assertRaises(ValueError):lift_wcs(self.w,info(4))
    def test_no_center_guess(self):
        for c,p in (([0,0],'fixture'),([3000,2000],'')):
            with self.assertRaises(ValueError):pose_input(self.w,info(),c,center_provenance=p,source_kind='synthetic_wcs',site={},clock_record={},event={})
    def test_pose_input(self):
        d=pose_input(self.w,info(),[3000,2000],center_provenance='synthetic fixture',source_kind='synthetic_wcs',site={},clock_record={},event={})
        self.assertEqual((d['width_px'],d['height_px']),(6040,4020));self.assertIsNone(d['combined_orientation_certificate'])
