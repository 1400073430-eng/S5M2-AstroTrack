import copy,unittest
import numpy as np
from astrotrack.sequence_stack import validate_ledger,weighted_rate_stack,process_sequence
from scripts.run_sequence_stack import fixture
class Sequence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.images,cls.vars,cls.records,_,_=fixture(17,'mixed')
    def test_duration(self):
        d,b=validate_ledger(self.records,self.images)
        self.assertEqual(d[:4].tolist(),[15,5,30,15]);self.assertAlmostEqual(b[0,0],14.998)
    def test_digest(self):
        a=copy.deepcopy(self.records);a[0]['frame_sha256']='a'*64
        with self.assertRaisesRegex(ValueError,'digest mismatch'):validate_ledger(a,self.images)
    def test_duplicate(self):
        a=copy.deepcopy(self.records);a[1]['frame_sha256']=a[0]['frame_sha256']
        with self.assertRaisesRegex(ValueError,'duplicate'):validate_ledger(a,self.images)
    def test_overlap(self):
        a=copy.deepcopy(self.records);a[1]['start_ns']=a[0]['end_ns']
        with self.assertRaisesRegex(ValueError,'overlap'):validate_ledger(a,self.images)
    def test_missing_time(self):
        a=copy.deepcopy(self.records);a[1]['independently_bounded']=False
        with self.assertRaisesRegex(ValueError,'unbounded'):validate_ledger(a,self.images)
    def test_gain(self):
        a=copy.deepcopy(self.records);a[1]['fixed_gain']=False
        with self.assertRaisesRegex(ValueError,'linear'):validate_ledger(a,self.images)
    def test_mixed_weight(self):
        x=np.stack([np.full((4,4),2.),np.full((4,4),4.),np.full((4,4),6.)]);v=np.stack([np.full((4,4),1.),np.full((4,4),2.),np.full((4,4),4.)]);d=np.array([5.,10.,20.]);b=np.column_stack((d-.1,d+.1))
        z,m=weighted_rate_stack(x,v,d,b)
        self.assertAlmostEqual(z[0,0],(2+4/2+6/4)/(1+1/2+1/4))
        self.assertAlmostEqual(m['integration_s'][0,0],35)
        self.assertAlmostEqual(m['integration_lower_s'][0,0],34.7)
    def test_uncovered(self):
        a=np.ones((5,4,4));v=np.ones_like(a);a[:,0,0]=np.nan
        z,m=weighted_rate_stack(a,v,[5]*5,[[4.9,5.1]]*5)
        self.assertTrue(np.isnan(z[0,0]));self.assertEqual(m['integration_s'][0,0],0)
    def test_clip(self):
        a=np.ones((6,4,4));v=np.ones_like(a);a[0,2,2]=1000
        z,m=weighted_rate_stack(a,v,[5]*6,[[4.9,5.1]]*6)
        self.assertEqual(m['count'][2,2],5);self.assertEqual(z[2,2],1)
    def test_mixed_reference_required(self):
        # Short 5s and long 30s cannot borrow the 15s PSF score.
        _,_,r=process_sequence(self.images[:8],self.vars[:8],self.records[:8])
        self.assertEqual(sum(x["status"]=="missing_exposure_matched_psf" for x in r["rows"]),4)
    def test_reference_scope(self):
        with self.assertRaisesRegex(ValueError,"uncertified"):process_sequence(self.images[:4],self.vars[:4],self.records[:4],shape_references={5:[self.images[1]]})
    def test_no_overcredit(self):
        im,v,rr,_,_=fixture(17,'equal')
        _,m,r=process_sequence(im[:4],v[:4],rr[:4])
        self.assertLessEqual(m['integration_s'].max(),r['accepted_seconds'])
        self.assertLess(r['accepted_seconds'],r['wall_s'])
