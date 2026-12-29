import unittest

from scripts.m71_preview import example, estimate, prefix, SETS
from astrotrack.center_tracking import sensor_prior
from astrotrack.star_prediction import infer


class ShortPreview(unittest.TestCase):
    def setUp(self):
        self.data,self.lens,_=example(seed=2)

    def test_explicit_opt_in(self):
        d=prefix(self.data,SETS["spaced3"])
        with self.assertRaisesRegex(ValueError,"need_5"):
            infer(d,self.lens,*sensor_prior(d,self.lens))
        _,f=estimate(self.lens,d)
        self.assertAlmostEqual(f["validation_span_s"],90.)
        self.assertLess(f["chosen_center_p95_px"],.2)
        self.assertEqual(len(self.data["frames"]),5)

    def test_frames_and_time(self):
        with self.assertRaisesRegex(ValueError,"only synthetic"):
            prefix(dict(self.data,session_id="other"),[0,3,4])
        for indices,reason in [([0,1],"need_3"),([0,0,1],"bad_preview_interval")]:
            with self.assertRaisesRegex(ValueError,reason):
                estimate(self.lens,prefix(self.data,indices))

    def test_last_frame_is_checked(self):
        d=prefix(self.data,[0,3,4])
        d["frames"][-1]["sample_ns"]-=6000000000
        with self.assertRaisesRegex(ValueError,"stale_preview"):
            estimate(self.lens,d)
