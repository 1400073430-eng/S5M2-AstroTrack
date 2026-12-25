import unittest
import numpy as np
from astrotrack.trajectory_gate import bound_marker,judge,simulate

class GateTests(unittest.TestCase):
    def test_valid_upper(self):
        b=bound_marker([0,1],[[0,0],[.2,0]],1,.01,0,.2)
        self.assertLessEqual(b[0],.2);self.assertGreaterEqual(b[1],.2)
    def test_edges(self):
        b=bound_marker([.3,.5],[[0,0],[0,0]],1,0,.01,1)
        self.assertAlmostEqual(b[2],.51)
    def test_missing_speed_or_position(self):
        for e,v in ((.01,None),(None,1)):
            b=bound_marker([0,1],[[0,0],[0,0]],1,e,0,v)
            self.assertEqual(judge([b])[2],'uncertain')
    def test_fail_without_speed(self):
        b=bound_marker([0,1],[[0,0],[.8,0]],1,.01,0,None)
        self.assertEqual(judge([b])[2],'fail')
    def test_empty(self):
        b=bound_marker([],np.empty((0,2)),1,.01,0,1)
        self.assertEqual(judge([b])[2],'uncertain')
    def test_bad_input(self):
        with self.assertRaises(ValueError):bound_marker([0,0],[[0,0],[0,0]],1,0,0,1)
    def test_hidden_pulse(self):
        z=simulate('hidden_pulse',60,20,'window',0)
        self.assertEqual(z['sample_verdict'],'pass')
        self.assertEqual(z['verdict'],'uncertain')
        self.assertEqual(z['deliberately_invalid_speed'],'pass')
