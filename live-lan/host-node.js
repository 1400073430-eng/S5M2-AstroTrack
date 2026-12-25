"use strict";
const http=require("node:http"),fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
const NS=1000000000n;
const args=process.argv.slice(2);
function opt(k,d){let i=args.indexOf(k);return i<0?d:args[i+1]}
function privateIP(s){if(!/^((0|[1-9][0-9]{0,2})\.){3}(0|[1-9][0-9]{0,2})$/.test(s))return false;let a=s.split(".").map(Number);return a.every(x=>x<=255)&&(a[0]===10||(a[0]===172&&a[1]>=16&&a[1]<=31)||(a[0]===192&&a[1]===168))}
const bind=opt("--bind",""),lat=Number(opt("--latitude",30)),mag=Number(opt("--magnetic-declination",0)),focal=Number(opt("--focal",50)),exposure=Number(opt("--exposure",60));
if(!privateIP(bind)||![lat,mag,focal,exposure].every(Number.isFinite)||lat< -90||lat>90||mag< -180||mag>180||focal<14||focal>500||exposure<1||exposure>300)throw Error("Invalid local bind or planning parameters");
const token=/^[0-9a-f]{16}$/.test(process.env.ASTROTRACK_PAIR_CODE||"")?process.env.ASTROTRACK_PAIR_CODE:crypto.randomBytes(8).toString("hex"),now=()=>process.hrtime.bigint();
let sess=null,seq=0,count=0,gaps=0,last=null,ack=null,clock=null;
function reset(){sess=null;seq=count=gaps=0;last=ack=clock=null}
function stamp(v){if(typeof v!=="string"||!/^\d{1,19}$/.test(v))throw Error("timestamp");return BigInt(v)}
const ms=x=>Number(x)/1e6;
function project(q,latitude=lat){const [w,x,y,z]=q,e=-2*(x*z+w*y),n=-2*(y*z-w*x),u=-(1-2*(x*x+y*y)),rad=Math.PI/180,clamp=x=>Math.max(-1,Math.min(1,x)),alt=Math.asin(clamp(u)),az=Math.hypot(e,n)<1e-4?null:((Math.atan2(e,n)/rad+mag)%360+360)%360;
const dec=Math.asin(clamp(Math.sin(latitude*rad)*Math.sin(alt)+(az===null?0:Math.cos(latitude*rad)*Math.cos(alt)*Math.cos(az*rad))));
const speed=6000/36*focal*7.292115e-5*Math.abs(Math.cos(dec));
return {alt_deg:alt/rad,az_deg:az,dec_deg:dec/rad,untracked_px_s:speed,untracked_displacement_px:speed*exposure}}
function receive(p,r){
if(!p||p.format!=="astrotrack_live_v1"||typeof p.session!=="string"||!/^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$/i.test(p.session)||!Number.isSafeInteger(p.seq)||p.seq<1||p.seq>10000000)throw Error("format");
const [e,c,s,a,b,utc]=["event_ns","callback_ns","send_ns","wall_before_ns","wall_after_ns","wall_utc_ms"].map(k=>stamp(p[k]));
if(!(0n<e&&e<=c&&c<=s&&0n<a&&a<=b&&b<=s&&s-e<=2n*NS&&utc>=1500000000000n&&utc<=4000000000000n))throw Error("stale");
if(!Array.isArray(p.q_wxyz)||p.q_wxyz.length!==4||!p.q_wxyz.every(Number.isFinite))throw Error("quaternion");
const norm=Math.hypot(...p.q_wxyz);if(norm<.98||norm>1.02)throw Error("quaternion norm");
if(!Number.isInteger(p.accuracy)||p.accuracy< -1||p.accuracy>3)throw Error("accuracy");
function optionalClock(g,earliest){if(g===undefined)return null;if(!g||typeof g!=="object")throw Error("clock");const ga=stamp(g.before_ns),gb=stamp(g.after_ns),gu=stamp(g.utc_ms);if(!(earliest<=ga&&ga<=gb&&gb<=s&&gu>=1500000000000n&&gu<=4000000000000n))throw Error("clock");return {utc_ms:Number(gu),bracket_ms:ms(gb-ga),mono_mid_ns:((ga+gb)/2n).toString(),after:gb};}
const gnss=optionalClock(p.gnss_clock,b),network=optionalClock(p.network_clock,gnss?gnss.after:b);
function expose(x){return x?{utc_ms:x.utc_ms,bracket_ms:x.bracket_ms,mono_mid_ns:x.mono_mid_ns,wall_difference_ms:x.utc_ms-Number(utc)-ms(BigInt(x.mono_mid_ns)-(a+b)/2n)}:null}
let location=null;if(p.location!==undefined){const f=p.location;if(!f||f.provider!=="gps"||![f.lat_deg,f.lon_deg,f.horizontal_accuracy_m].every(Number.isFinite)||Math.abs(f.lat_deg)>90||Math.abs(f.lon_deg)>180||f.horizontal_accuracy_m<=0||f.horizontal_accuracy_m>100)throw Error("location");const ft=stamp(f.fix_mono_ns),fu=stamp(f.fix_utc_ms);if(!(0n<ft&&ft<=s&&s-ft<=5n*NS&&fu>=1500000000000n&&fu<=4000000000000n))throw Error("location time");for(const [key,min,max] of [["altitude_m",-12000,100000],["vertical_accuracy_m",0,100000]])if(f[key]!==undefined&&(!Number.isFinite(f[key])||f[key]<min||f[key]>max))throw Error("location optional");location={lat_deg:f.lat_deg,lon_deg:f.lon_deg,horizontal_accuracy_m:f.horizontal_accuracy_m,fix_utc_ms:Number(fu),fix_mono_ns:ft.toString(),age_at_send_ms:ms(s-ft),altitude_m:f.altitude_m??null,vertical_accuracy_m:f.vertical_accuracy_m??null,provider:"gps"};}
const app_version=p.app_version==="0.5"?"0.5":null;
if(location&&!app_version)throw Error("location version");
const clocks={wall:{utc_ms:Number(utc),bracket_ms:ms(b-a),mono_mid_ns:((a+b)/2n).toString()},gnss:expose(gnss),network:expose(network),phone_send_mono_ns:s.toString(),host_receive_mono_ns:r.toString()};
if(sess!==p.session){if(last&&r-last.received<3n*NS){let err=Error("active session");err.code=409;throw err}reset();sess=p.session}
if(p.seq<=seq||(last&&(e<last.event||s<=last.send)))throw Error("replay");
clock=null;
if(ack&&p.prior_ack&&p.prior_ack.seq===ack.seq){let t3=stamp(p.prior_ack.client_receive_ns),lo=ack.t2-t3,hi=ack.t1-ack.t0;if(ack.t0<=t3&&t3<=s&&hi>=lo&&hi-lo<=2n*NS)clock={rtt_network_bound_ms:ms(hi-lo),offset_interval_width_ms:ms(hi-lo),midpoint_uncertainty_ms:ms(hi-lo)/2,offset_lower_ns:lo.toString(),offset_upper_ns:hi.toString(),offset_mid_ns:((lo+hi)/2n).toString(),ack_seq:ack.seq}}
gaps+=Math.max(0,p.seq-seq-1);seq=p.seq;count++;last={event:e,send:s,received:r,q_wxyz:p.q_wxyz.map(v=>v/norm),accuracy:p.accuracy,sensor_callback_delay_ms:ms(c-e),age_at_send_ms:ms(s-e),gnss_available:!!gnss,wall_clock_bracket_ms:ms(b-a),location,clocks,app_version};
let t2=now();ack={seq,t0:s,t1:r,t2};return {seq,server_receive_ns:r.toString(),server_send_ns:t2.toString()}}
function send(res,status,data,type="application/json"){const b=Buffer.isBuffer(data)?data:Buffer.from(JSON.stringify(data));res.writeHead(status,{"Content-Type":type,"Content-Length":b.length,"Cache-Control":"no-store","X-Content-Type-Options":"nosniff"});res.end(b)}
function auth(req){let v=req.headers["x-astrotrack-pair"];return typeof v==="string"&&/^[0-9a-f]{16}$/.test(v)&&crypto.timingSafeEqual(Buffer.from(v),Buffer.from(token))}
const ingress=http.createServer({requestTimeout:4000,headersTimeout:3000},(req,res)=>{
 if(req.method!=="POST"||req.url!=="/telemetry")return send(res,404,{error:"not found"});
 if(!auth(req))return send(res,403,{error:"pair code"});
 let len=Number(req.headers["content-length"]);if(req.headers["transfer-encoding"]||req.headers["content-type"]!=="application/json"||!Number.isInteger(len)||len<1||len>4096)return send(res,400,{error:"size"});
 let chunks=[],size=0;req.on("data",b=>{size+=b.length;if(size>4096){req.destroy();return}chunks.push(b)});
 req.on("end",()=>{if(size!==len)return send(res,400,{error:"short body"});let r=now();try{send(res,200,receive(JSON.parse(Buffer.concat(chunks).toString("utf8")),r))}catch(e){send(res,e.code===409?409:400,{error:"invalid telemetry"})}});
});
const dash=http.createServer({requestTimeout:4000,headersTimeout:3000},(req,res)=>{
 if(req.method!=="GET"||!["127.0.0.1:8766","localhost:8766"].includes(req.headers.host))return send(res,404,{error:"not found"});
 if(req.url==="/")return send(res,200,fs.readFileSync(path.join(__dirname,"dashboard.html")),"text/html; charset=utf-8");
 if(req.url!=="/status")return send(res,404,{error:"not found"});
 let age=last?ms(now()-last.received):null;if(age===null||age<0||age>=1500)return send(res,200,{connected:false,age_ms:age,count,gaps,scope:"no recent data"});
 const location=last.location&&last.location.age_at_send_ms+age<=5000?{...last.location,age_ms:last.location.age_at_send_ms+age}:null;
 return send(res,200,{connected:true,age_ms:age,count,gaps,clock,simulation:project(last.q_wxyz,location?location.lat_deg:lat),latitude_source:location?"phone_gps":"configured_reference",q_wxyz:last.q_wxyz,accuracy:last.accuracy,sensor_callback_delay_ms:last.sensor_callback_delay_ms,age_at_send_ms:last.age_at_send_ms,gnss_available:last.gnss_available,wall_clock_bracket_ms:last.wall_clock_bracket_ms,location,clocks:last.clocks,app_version:last.app_version});
});
ingress.on("error",e=>{console.error("LAN bind failed:",e.code);process.exit(1)});dash.on("error",e=>{console.error("Dashboard bind failed:",e.code);process.exit(1)});
ingress.listen(8765,bind,()=>dash.listen(8766,"127.0.0.1",()=>{console.log("LAN IP:",bind);console.log("Pair code:",token);console.log("Dashboard: http://127.0.0.1:8766/");console.log("Ctrl+C to stop")}));
