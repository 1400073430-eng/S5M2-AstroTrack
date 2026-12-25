import unittest
from astrotrack.trail_pool import *
class PoolTests(unittest.TestCase):
    def star(self,L=1.0):
        return {"valid":True,"fits":{k:{"bic":0 if k=="linear" else 20,"length":L if k!="zero" else 0} for k in MODELS}}
    def test_minimum(self):
        self.assertFalse(pool([self.star()]*14,"green")["valid"])
        self.assertTrue(pool([self.star()]*15,"green")["valid"])
    def test_decision(self):
        self.assertEqual(pool([self.star(1.)]*16,"green")["decision"],"below")
        self.assertEqual(pool([self.star(1.5)]*16,"green")["decision"],"above")
    def test_heterogeneity(self):
        r=pool([self.star(.5)]*8+[self.star(1.8)]*8,"green")
        self.assertTrue(r["heterogeneous_flag"])
        self.assertEqual(r["decision"],"uncertain")
    def test_ambiguous_models(self):
        a=self.star(1.5);a["fits"]["step"]={"bic":0,"length":1.}
        self.assertEqual(pool([a]*16,"green")["decision"],"uncertain")
