"""AstroTrack trusted-LAN simulation receiver. No camera commands or internet relay."""
import argparse,hmac,ipaddress,json,math,secrets,threading,time,uuid,webbrowser
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
NS=1_000_000_000
PRIVATE=[ipaddress.ip_network(x) for x in ('10.0.0.0/8','172.16.0.0/12','192.168.0.0/16')]
def private_ip(s):
    try:
        a=ipaddress.IPv4Address(s)
        return any(a in n for n in PRIVATE)
    except ValueError:return False
def timestamp(v):
    if not isinstance(v,str) or not v.isdigit() or len(v)>19:raise ValueError('invalid timestamp')
    return int(v)
def nfloat(v):
    if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v):raise ValueError('invalid number')
    return float(v)
def project(q,lat_deg,magnetic_deg,focal,exposure):
    # Phone back axis -Z in Android magnetic ENU; no calibrated camera extrinsics.
    w,x,y,z=q
    east=-2*(x*z+w*y);north=-2*(y*z-w*x);up=-(1-2*(x*x+y*y))
    altitude=math.asin(max(-1,min(1,up)))
    if math.hypot(east,north)<1e-4:
        az=None;dec=math.asin(max(-1,min(1,math.sin(math.radians(lat_deg))*up)))
    else:
        az=(math.degrees(math.atan2(east,north))+magnetic_deg)%360
        dec=math.asin(max(-1,min(1,math.sin(math.radians(lat_deg))*math.sin(altitude)+math.cos(math.radians(lat_deg))*math.cos(altitude)*math.cos(math.radians(az)))))
    speed=6000/36*focal*7.292115e-5*abs(math.cos(dec))
    return dict(alt_deg=math.degrees(altitude),az_deg=az,dec_deg=math.degrees(dec),untracked_px_s=speed,untracked_displacement_px=speed*exposure)
class State:
    def __init__(self,token):self.token=token;self.lock=threading.Lock();self.reset()
    def reset(self):
        self.session=None;self.seq=0;self.last=None;self.count=0;self.gaps=0;self.ack=None;self.clock=None
    def accept(self,p,recv):
        if not isinstance(p,dict) or p.get('format')!='astrotrack_live_v1':raise ValueError('wrong format')
        session=str(uuid.UUID(p['session']));seq=p['seq']
        if isinstance(seq,bool) or not isinstance(seq,int) or not 1<=seq<=10_000_000:raise ValueError('sequence')
        event,callback,send,a,b,utc=[timestamp(p[k]) for k in ('event_ns','callback_ns','send_ns','wall_before_ns','wall_after_ns','wall_utc_ms')]
        if not 0<event<=callback<=send or not 0<a<=b<=send or send-event>2*NS:raise ValueError('stale or invalid sensor')
        if not 1_500_000_000_000<=utc<=4_000_000_000_000:raise ValueError('bad wall')
        q=[nfloat(v) for v in p['q_wxyz']]
        if len(q)!=4:raise ValueError('quaternion')
        norm=math.sqrt(sum(x*x for x in q))
        if not .98<=norm<=1.02:raise ValueError('quaternion norm')
        q=[v/norm for v in q]
        accuracy=p['accuracy']
        if isinstance(accuracy,bool) or not isinstance(accuracy,int) or not -1<=accuracy<=3:raise ValueError('accuracy')
        def optional_clock(key,earliest):
            if key not in p:return None,earliest
            g=p[key];ga,gb,gu=[timestamp(g[k]) for k in ('before_ns','after_ns','utc_ms')]
            if not earliest<=ga<=gb<=send or not 1_500_000_000_000<=gu<=4_000_000_000_000:raise ValueError('bad optional clock')
            mid=(ga+gb)//2
            return dict(utc_ms=gu,bracket_ms=(gb-ga)/1e6,mono_mid_ns=str(mid),wall_difference_ms=gu-utc-(mid-(a+b)//2)/1e6),gb
        gnss,gb=optional_clock('gnss_clock',b)
        network,_=optional_clock('network_clock',gb)
        clocks=dict(wall=dict(utc_ms=utc,bracket_ms=(b-a)/1e6,mono_mid_ns=str((a+b)//2)),gnss=gnss,network=network,phone_send_mono_ns=str(send),host_receive_mono_ns=str(recv))
        app_version='0.5' if p.get('app_version')=='0.5' else None
        location=None
        if 'location' in p:
            f=p['location']
            if app_version is None or f['provider']!='gps':raise ValueError('location version/provider')
            la,lon,acc=[nfloat(f[k]) for k in ('lat_deg','lon_deg','horizontal_accuracy_m')]
            if not (-90<=la<=90 and -180<=lon<=180 and 0<acc<=100):raise ValueError('location invalid')
            ft,fu=[timestamp(f[k]) for k in ('fix_mono_ns','fix_utc_ms')]
            if not (0<ft<=send and send-ft<=5*NS and 1_500_000_000_000<=fu<=4_000_000_000_000):raise ValueError('location time')
            location=dict(provider='gps',lat_deg=la,lon_deg=lon,horizontal_accuracy_m=acc,fix_utc_ms=fu,fix_mono_ns=str(ft),age_at_send_ms=(send-ft)/1e6)
            for key,lo,hi in [('altitude_m',-12000,100000),('vertical_accuracy_m',0,100000)]:
                value=nfloat(f[key]) if key in f else None
                if value is not None and not lo<=value<=hi:raise ValueError('location optional')
                location[key]=value
        with self.lock:
            if self.session!=session:
                if self.last and recv-self.last['received_ns']<3*NS:raise PermissionError('another phone connected')
                self.reset();self.session=session
            if seq<=self.seq:raise ValueError('replayed sequence')
            if self.last and (event<self.last['event_ns'] or send<=self.last['send_ns']):raise ValueError('nonmonotonic')
            # The only host-side clock certificate is a causal interval from an
            # acknowledged exchange; it is not absolute UTC or exposure timing.
            self.clock=None
            if self.ack and isinstance(p.get('prior_ack'),dict):
                prev=p['prior_ack'];last_seq,ts0,ts1,ts2=self.ack
                if prev.get('seq')==last_seq:
                    ts3=timestamp(prev['client_receive_ns'])
                    lo=ts2-ts3;hi=ts1-ts0
                    if ts0<=ts3<=send and 0<=hi-lo<=2*NS:
                        self.clock=dict(rtt_network_bound_ms=(hi-lo)/1e6,offset_interval_width_ms=(hi-lo)/1e6,
                                        midpoint_uncertainty_ms=(hi-lo)/2e6,offset_mid_ns=str((lo+hi)//2),offset_lower_ns=str(lo),offset_upper_ns=str(hi),ack_seq=last_seq)
                    else:self.clock=None
            self.gaps+=max(0,seq-self.seq-1);self.seq=seq;self.count+=1
            self.last=dict(event_ns=event,send_ns=send,received_ns=recv,q_wxyz=q,accuracy=accuracy,
                           sensor_callback_delay_ms=(callback-event)/1e6,age_at_send_ms=(send-event)/1e6,
                           gnss_available=gnss is not None,wall_clock_bracket_ms=(b-a)/1e6,location=location,clocks=clocks,app_version=app_version)
            transmit=time.monotonic_ns();self.ack=(seq,send,recv,transmit)
            return dict(seq=seq,server_receive_ns=str(recv),server_send_ns=str(transmit))
    def snapshot(self,lat,focal,mag,exposure):
        with self.lock:
            age=(time.monotonic_ns()-self.last['received_ns'])/1e6 if self.last else None
            active=age is not None and 0<=age<1500
            if not active:return dict(connected=False,age_ms=age,count=self.count,gaps=self.gaps,scope='no recent data')
            s=self.last.copy()
            for k in ('event_ns','send_ns','received_ns'):s.pop(k)
            clock=self.clock.copy() if self.clock else None
            location=s['location']
            if location and location['age_at_send_ms']+age<=5000:
                location=dict(location,age_ms=location['age_at_send_ms']+age)
            else:location=None
            s['location']=location
            return dict(connected=True,age_ms=age,count=self.count,gaps=self.gaps,clock=clock,
                        latitude_source='phone_gps' if location else 'configured_reference',
                        simulation=project(s['q_wxyz'],location['lat_deg'] if location else lat,mag,focal,exposure),**s)
def handler(state,dashboard,params):
    class Handler(BaseHTTPRequestHandler):
        def setup(self):
            super().setup();self.connection.settimeout(3)
        def log_message(self,*args):pass
        def reply(self,code,body,kind='application/json'):
            if isinstance(body,dict):body=json.dumps(body,allow_nan=False).encode()
            self.send_response(code);self.send_header('Content-Type',kind);self.send_header('Content-Length',str(len(body)));self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff');self.end_headers()
            try:self.wfile.write(body)
            except (OSError,ConnectionError):pass
        def do_GET(self):
            if not dashboard or self.headers.get('Host') not in (f'127.0.0.1:{self.server.server_port}',f'localhost:{self.server.server_port}'):return self.reply(404,dict(error='not found'))
            if self.path=='/':return self.reply(200,Path(__file__).with_name('dashboard.html').read_bytes(),'text/html; charset=utf-8')
            if self.path=='/status':return self.reply(200,state.snapshot(*params))
            return self.reply(404,dict(error='not found'))
        def do_POST(self):
            if dashboard or self.path!='/telemetry':return self.reply(404,dict(error='not found'))
            if not hmac.compare_digest(self.headers.get('X-AstroTrack-Pair',''),state.token):return self.reply(403,dict(error='pair code'))
            try:
                if self.headers.get('Transfer-Encoding') or self.headers.get('Content-Type')!='application/json':raise ValueError('content type')
                size=int(self.headers.get('Content-Length','0'))
                if not 1<=size<=4096:raise ValueError('body size')
                raw=self.rfile.read(size)
                if len(raw)!=size:raise ValueError('short body')
                recv=time.monotonic_ns()
                reply=state.accept(json.loads(raw),recv)
                self.reply(200,reply)
            except PermissionError:self.reply(409,dict(error='active session'))
            except (ValueError,TypeError,KeyError,AttributeError,OverflowError,OSError):self.reply(400,dict(error='invalid telemetry'))
    return Handler
def main():
    p=argparse.ArgumentParser();p.add_argument('--bind',required=True,help='电脑的 Wi-Fi/以太网 RFC1918 IPv4 地址，不使用0.0.0.0')
    p.add_argument('--latitude',type=float,default=30);p.add_argument('--magnetic-declination',type=float,default=0)
    p.add_argument('--focal',type=float,default=50);p.add_argument('--exposure',type=float,default=60);a=p.parse_args()
    if not private_ip(a.bind):p.error('仅允许私有局域网地址')
    if not all(math.isfinite(v) for v in (a.latitude,a.magnetic_declination,a.focal,a.exposure)) or not (-90<=a.latitude<=90 and -180<=a.magnetic_declination<=180 and 14<=a.focal<=500 and 1<=a.exposure<=300):p.error('参数超出范围')
    state=State(secrets.token_hex(8));params=(a.latitude,a.focal,a.magnetic_declination,a.exposure)
    ingress=ThreadingHTTPServer((a.bind,8765),handler(state,False,params));dash=ThreadingHTTPServer(('127.0.0.1',8766),handler(state,True,params))
    thread=threading.Thread(target=ingress.serve_forever,daemon=True);thread.start()
    print('手机APP内输入电脑IP:',a.bind,flush=True);print('本次配对码:',state.token,flush=True)
    print('电脑仪表盘: http://127.0.0.1:8766/ | Ctrl+C停止',flush=True)
    print('当前模拟纬度/焦距/时长:',a.latitude,a.focal,a.exposure,'仅作为示例；不是真机追踪',flush=True)
    webbrowser.open('http://127.0.0.1:8766/')
    try:dash.serve_forever()
    except KeyboardInterrupt:pass
    finally:ingress.shutdown();ingress.server_close();dash.server_close()
if __name__=='__main__':main()
