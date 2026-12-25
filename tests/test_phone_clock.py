import copy,unittest
from astrotrack.phone_clock import analyze,GPS_EPOCH_NS,NS
def fixture():
    start=100*NS;utc=1_800_000_000*NS;end=start+121*NS
    d=dict(format='astrotrack_phone_clock_v1',clock='elapsedRealtimeNanos',start_mono_ns=str(start),end_mono_ns=str(end),stop_reason='time_cap',clocks=[],gnss_clocks=[],gps_fixes=[],sensor_timing=[])
    for i in range(121):
        t=start+i*NS;u=utc+i*NS
        a=dict(before_ns=str(t),after_ns=str(t+1000),utc_ms=str(u//1_000_000))
        d['clocks'].append(dict(wall=a.copy(),gnss_api=a.copy(),network_api=a.copy()))
        d['gnss_clocks'].append(dict(callback_mono_ns=str(t+10_000_000),clock_mono_ns=str(t),time_ns=str(u-GPS_EPOCH_NS+18*NS),full_bias_ns='0',bias_ns=0.,leap_seconds=18,discontinuity_count=1,clock_mono_uncertainty_ns_1sigma=50,bias_uncertainty_ns_1sigma=50,time_uncertainty_ns_1sigma=50))
        d['gps_fixes'].append(dict(provider='gps',mock=False,fix_mono_ns=str(t),callback_mono_ns=str(t+20_000_000),fix_utc_ms=str(u//1_000_000)))
        d['sensor_timing'].append(dict(event_mono_ns=str(t),callback_mono_ns=str(t+2_000_000),nonmonotonic=False))
    return d
class TestPhoneClock(unittest.TestCase):
    def test_stable(self):
        r=analyze(fixture());self.assertFalse(r['calibration_ready'])
        s=r['sources']['raw_gnss']['segments'][0];self.assertEqual(s['relative_60s_ms']['max_ms'],0);self.assertEqual(r['sensor']['callback_delay']['max_ms'],2)
    def test_missing(self):
        d=fixture();d['gnss_clocks'][0]['leap_seconds']=None
        self.assertEqual(analyze(d)['sources']['raw_gnss']['missing'],1)
    def test_step(self):
        d=fixture();d['clocks'][61]['wall']['utc_ms']=str(int(d['clocks'][61]['wall']['utc_ms'])+1000)
        self.assertIn('wall_clock_changed_over_10ms',analyze(d)['warnings'])
    def test_discontinuity(self):
        d=fixture()
        for a in d['gnss_clocks'][60:]:a['discontinuity_count']=2
        r=analyze(d);self.assertIn('gnss_clock_discontinuity',r['warnings']);self.assertEqual(len(r['sources']['raw_gnss']['segments']),2)
    def test_mock(self):
        d=fixture();d['gps_fixes'][1]['mock']=True
        self.assertEqual(analyze(d)['sources']['gps_fix']['mock_or_unverified'],1)
    def test_negative_delay(self):
        d=fixture();d['sensor_timing'][1]['callback_mono_ns']='1'
        self.assertEqual(analyze(d)['sensor']['invalid'],1)
    def test_wrong_format(self):
        d=fixture();d['format']='other'
        with self.assertRaises(ValueError):analyze(d)
    def test_no_reference(self):
        d=fixture();d['gnss_clocks']=[];d['gps_fixes']=[]
        r=analyze(d);self.assertFalse(r['calibration_ready']);self.assertIn('no_complete_raw_gnss_clock',r['warnings'])
if __name__=='__main__':unittest.main()
