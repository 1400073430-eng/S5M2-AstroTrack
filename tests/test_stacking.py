import unittest
import numpy as np
from astrotrack.stacking import stars,register,rot,warp,robust_stack,process
from scripts.run_stacking_matrix import catalog,render,SHAPE
class Stack(unittest.TestCase):
    def test_blank(self):self.assertEqual(len(stars(np.zeros((80,80)))),0)
    def test_shape(self):
        with self.assertRaises(ValueError):stars(np.zeros(20))
    def test_rigid(self):
        rng=np.random.default_rng(8);p=rng.uniform([30,30],[480,350],(40,2));c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2]);a=.021;t=np.array([12.,-8.])
        q=(p-c)@rot(a).T+c+t
        r=register(q,p,SHAPE)
        self.assertEqual(r['status'],'registered')
        pred=(q-c)@rot(r['rotation_rad']).T+c+r['translation_xy']
        self.assertLess(np.max(np.linalg.norm(pred-p,axis=1)),1e-6)
    def test_insufficient(self):
        p=np.zeros((4,2));self.assertEqual(register(p,p,SHAPE)['status'],'insufficient_stars')
    def test_warp(self):
        a=np.zeros((20,20));a[10,12]=1.
        r=dict(rotation_rad=0.,translation_xy=[-2,0],center_xy=[9.5,9.5])
        z=warp(a,r);self.assertEqual(z[10,10],1.);self.assertTrue(np.isnan(z[10,-1]))
    def test_cosmic_clip(self):
        a=[np.ones((10,10)) for _ in range(8)];a[0][5,5]=1000
        z,n=robust_stack(a);self.assertEqual(z[5,5],1);self.assertEqual(n[5,5],7)
    def test_coverage(self):
        a=[np.ones((10,10)) for _ in range(5)]
        for b in a:b[0,0]=np.nan
        z,n=robust_stack(a);self.assertEqual(n[0,0],0);self.assertTrue(np.isnan(z[0,0]))
    def test_bad_reference(self):
        with self.assertRaises(ValueError):process([np.zeros((80,80))]*3)
    def test_scale_rejection(self):
        rng=np.random.default_rng(8);p=rng.uniform([30,30],[480,350],(40,2));c=np.array([(SHAPE[1]-1)/2,(SHAPE[0]-1)/2]);q=1.003*(p-c)+c
        self.assertEqual(register(q,p,SHAPE)["status"],"nonrigid_scale_reject")
    def test_mild_trail(self):
        p,f=catalog(109)
        data=[render(p,f,10900+i,0,np.zeros(2),"good") for i in range(3)]
        data.append(render(p,f,10903,.018,np.array([8.,-5.]),"good",trail_px=1.5))
        _,_,rows=process(data)
        self.assertEqual(rows[-1]["status"],"trail_gate_reject")
    def test_bad_frame_rejection(self):
        p,f=catalog(17)
        data=[render(p,f,100+i,0,np.zeros(2),k) for i,k in enumerate(('good','good','good','defocus','trail','cloud'))]
        z,n,rows=process(data)
        self.assertEqual(sum(r['status']=='registered' for r in rows),3)
        self.assertTrue(np.isfinite(z[100,100]))
