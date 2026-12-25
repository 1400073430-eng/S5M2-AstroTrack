"""Local integration with a simulated handset, never actual camera or phone."""
import json,threading,time,unittest,uuid,urllib.request,urllib.error,math
from http.server import ThreadingHTTPServer
from host import State,handler,private_ip,project
def packet(session,seq,ang=0,offset=3_000_000_000,ack=None):
    t=time.monotonic_ns()+offset
    p=dict(format='astrotrack_live_v1',session=session,seq=seq,event_ns=str(t-2_000_000),callback_ns=str(t-1_000_000),send_ns=str(t),accuracy=3,q_wxyz=[math.cos(ang/2),math.sin(ang/2),0,0],wall_before_ns=str(t-500000),wall_after_ns=str(t-100000),wall_utc_ms=str(time.time_ns()//1_000_000))
    if ack:p['prior_ack']=ack
    return p
class Test(unittest.TestCase):
    def setUp(self):
        self.state=State('0123456789abcdef');self.params=(30,50,0,60)
        self.server=ThreadingHTTPServer(('127.0.0.1',0),handler(self.state,False,self.params))
        self.dash=ThreadingHTTPServer(('127.0.0.1',0),handler(self.state,True,self.params))
        for s in (self.server,self.dash):threading.Thread(target=s.serve_forever,daemon=True).start()
        self.url='http://127.0.0.1:'+str(self.server.server_port)
        self.du='http://127.0.0.1:'+str(self.dash.server_port)
        self.session=str(uuid.uuid4())
    def tearDown(self):
        for s in (self.server,self.dash):s.shutdown();s.server_close()
    def send(self,p,key='0123456789abcdef'):
        req=urllib.request.Request(self.url+'/telemetry',data=json.dumps(p).encode(),headers={'Content-Type':'application/json','X-AstroTrack-Pair':key})
        try:
            with urllib.request.urlopen(req,timeout=2) as f:return f.status,json.load(f)
        except urllib.error.HTTPError as e:return e.code,json.load(e)
    def test_pair_and_replay(self):
        p=packet(self.session,1);self.assertEqual(self.send(p,'bad')[0],403);self.assertEqual(self.send(p)[0],200);self.assertEqual(self.send(p)[0],400)
        self.assertEqual(self.send(packet(str(uuid.uuid4()),1))[0],409)
    def test_bad_quaternion(self):
        p=packet(self.session,1);p['q_wxyz']=[0,0,0,0];self.assertEqual(self.send(p)[0],400)
    def test_stale(self):
        p=packet(self.session,1);p['event_ns']=str(int(p['send_ns'])-3_000_000_000);self.assertEqual(self.send(p)[0],400)
    def test_visibility(self):
        with self.assertRaises(urllib.error.HTTPError):urllib.request.urlopen(self.url+'/status')
        with urllib.request.urlopen(self.du+'/') as f:self.assertIn(b'AstroTrack',f.read())
    def test_geometry(self):
        self.assertFalse(private_ip('0.0.0.0'));self.assertFalse(private_ip('8.8.8.8'));self.assertTrue(private_ip('192.168.1.4'))
        r=project([1,0,0,0],30,0,50,60);self.assertAlmostEqual(r['alt_deg'],-90);self.assertAlmostEqual(r['dec_deg'],-30)
    def test_v05_location_clock(self):
        def fixture(seq,age=1000000):
            p=packet(self.session,seq);t=int(p['send_ns']);utc=p['wall_utc_ms'];p.update(app_version='0.5',gnss_clock=dict(before_ns=str(t-90000),after_ns=str(t-80000),utc_ms=utc),network_clock=dict(before_ns=str(t-70000),after_ns=str(t-60000),utc_ms=utc),location=dict(provider='gps',lat_deg=12.5,lon_deg=23.5,horizontal_accuracy_m=4,fix_mono_ns=str(t-age),fix_utc_ms=utc,altitude_m=30,vertical_accuracy_m=5));return p
        self.assertEqual(self.send(fixture(1))[0],200)
        q=self.state.snapshot(*self.params)
        self.assertEqual(q['app_version'],'0.5');self.assertEqual(q['location']['lat_deg'],12.5);self.assertEqual(q['latitude_source'],'phone_gps');self.assertAlmostEqual(q['simulation']['dec_deg'],-12.5);self.assertEqual(q['clocks']['gnss']['utc_ms'],q['clocks']['wall']['utc_ms']);self.assertIsNotNone(q['clocks']['network'])
        for key,value in [('lat_deg',91),('lon_deg',181),('horizontal_accuracy_m',101),('fix_mono_ns','1')]:
            p=fixture(2);p['location'][key]=value;self.assertEqual(self.send(p)[0],400)
        p=fixture(2);del p['location'];self.assertEqual(self.send(p)[0],200);self.assertIsNone(self.state.snapshot(*self.params)['location']);self.assertEqual(self.state.snapshot(*self.params)['latitude_source'],'configured_reference')
        self.assertEqual(self.send(fixture(3,4_990_000_000))[0],200);time.sleep(.03);self.assertIsNone(self.state.snapshot(*self.params)['location'])
        time.sleep(1.6);self.assertNotIn('clocks',self.state.snapshot(*self.params))
    def test_live_5hz(self):
        prior=None;view=[];timing=[];start=time.monotonic()
        for i in range(1,61):
            deadline=start+(i-1)*.2
            time.sleep(max(0,deadline-time.monotonic()))
            p=packet(self.session,i,ang=.4+i*.01,ack=prior)
            code,_=self.send(p);t3=time.monotonic_ns()+3_000_000_000;self.assertEqual(code,200)
            prior=dict(seq=i,client_receive_ns=str(t3))
            with urllib.request.urlopen(self.du+'/status',timeout=2) as f:r=json.load(f)
            self.assertTrue(r['connected']);self.assertEqual(r['count'],i);view.append(r['simulation']['dec_deg'])
            if r['clock']:timing.append(r['clock']['midpoint_uncertainty_ms'])
        self.assertEqual(len(timing),59);self.assertGreater(max(view)-min(view),1)
        self.assertEqual(r['gaps'],0)
        print('LIVE_SYNTHETIC',json.dumps(dict(packets=60,seconds=time.monotonic()-start,ack_intervals=len(timing),median_half_interval_ms=sorted(timing)[len(timing)//2],max_half_interval_ms=max(timing),declination_range=[min(view),max(view)],gaps=r['gaps'])))
        time.sleep(1.6)
        with urllib.request.urlopen(self.du+'/status') as f:self.assertFalse(json.load(f)['connected'])
if __name__=='__main__':unittest.main()
