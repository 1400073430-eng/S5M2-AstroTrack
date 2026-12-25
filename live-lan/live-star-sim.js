"use strict";
const http=require("node:http");
const pi=Math.PI,rad=pi/180,omega=7.292115e-5,px=6000/36;
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),add=(a,b)=>a.map((x,i)=>x+b[i]),scale=(a,k)=>a.map(x=>x*k),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],norm=a=>Math.hypot(...a),unit=a=>scale(a,1/norm(a)),clamp=x=>Math.max(-1,Math.min(1,x));
function rot(v,k,t){return add(add(scale(v,Math.cos(t)),scale(cross(k,v),Math.sin(t))),scale(k,dot(k,v)*(1-Math.cos(t))))}
function fromQ(q,v){const [w,...r]=q;return add(v,scale(cross(r,add(cross(r,v),scale(v,w))),2))}
function pose(f,lat){return {alt_deg:Math.asin(clamp(f[2]))/rad,az_deg:Math.hypot(f[0],f[1])<1e-4?null:((Math.atan2(f[0],f[1])/rad)+360)%360,dec_deg:Math.asin(clamp(dot(f,[0,Math.cos(lat),Math.sin(lat)])))/rad}}
function star(ra,dec,unix,lat,lon){const d=unix/86400000+2440587.5-2451545;const gmst=(280.46061837+360.98564736629*d)*rad;const h=gmst+lon-ra;return [-Math.cos(dec)*Math.sin(h),Math.cos(lat)*Math.sin(dec)-Math.sin(lat)*Math.cos(dec)*Math.cos(h),Math.sin(lat)*Math.sin(dec)+Math.cos(lat)*Math.cos(dec)*Math.cos(h)]}
function basis(f){let r=cross(f,[0,0,1]);if(norm(r)<1e-8)r=[1,0,0];r=unit(r);return [r,unit(cross(r,f))]}
function simulate(f,right,up,pole,focal,seconds,crop){
 const w=18*crop,h=12*crop;let grid=[];
 for(let y=0;y<=12;y++)for(let x=0;x<=16;x++){let X=-w+2*w*x/16,Y=-h+2*h*y/12;grid.push({X,Y,v:unit(add(f,add(scale(right,X/focal),scale(up,Y/focal))))})}
 let max=0,mid=0,maxShift=0,maxRoll=0,centerRaw=0;
 for(let k=1;k<=30;k++){const t=seconds*k/30;let points=grid.map(g=>{let v=rot(g.v,pole,-omega*t),z=dot(v,f);if(z<=0)throw Error("projection out");return {X:g.X,Y:g.Y,x:focal*dot(v,right)/z,y:focal*dot(v,up)/z}});
 let mx=points.reduce((s,p)=>s+p.x,0)/points.length,my=points.reduce((s,p)=>s+p.y,0)/points.length;
 let a=0,b=0;for(let p of points){a+=(p.x-mx)*p.X+(p.y-my)*p.Y;b+=(p.x-mx)*p.Y-(p.y-my)*p.X}let r=Math.atan2(b,a),co=Math.cos(r),si=Math.sin(r);
 let err=points.map(p=>px*Math.hypot(co*(p.x-mx)-si*(p.y-my)-p.X,si*(p.x-mx)+co*(p.y-my)-p.Y));
 max=Math.max(max,...err);mid=Math.max(mid,err.slice().sort((a,b)=>a-b)[Math.floor(err.length/2)]);maxShift=Math.max(maxShift,Math.hypot(mx,my));maxRoll=Math.max(maxRoll,Math.abs(r/rad));
 let c=points[Math.floor(points.length/2)];centerRaw=Math.max(centerRaw,px*Math.hypot(c.x,c.y));
 }return {focal_mm:focal,exposure_s:seconds,crop,camera_center_untracked_px:+centerRaw.toFixed(3),rigid_fit_max_residual_px:+max.toFixed(3),rigid_fit_max_median_px:+mid.toFixed(3),ideal_shift_demand_mm:+maxShift.toFixed(4),ideal_roll_deg:+maxRoll.toFixed(4)}}
http.get("http://127.0.0.1:8766/status",res=>{let chunks=[];res.on("data",x=>chunks.push(x));res.on("end",()=>{try{let s=JSON.parse(Buffer.concat(chunks));if(!s.connected||!s.location||!s.clocks?.gnss)throw Error("No fresh GPS/GNSS");let lat=s.location.lat_deg*rad,lon=s.location.lon_deg*rad,pole=[0,Math.cos(lat),Math.sin(lat)];let f=fromQ(s.q_wxyz,[0,0,-1]),p=pose(f,lat);
 let target=star(10.6847083*rad,41.26875*rad,s.clocks.gnss.utc_ms,lat,lon),tp=pose(target,lat),[right,up]=basis(target);const combos=[[24,300],[50,60],[50,300],[100,170],[200,80],[500,30]];let rows=[];for(let [fl,t] of combos)for(let crop of [1,2/3])rows.push(simulate(target,right,up,pole,fl,t,crop));
 const out={app_version:s.app_version,gps_available:true,gps_accuracy_m:s.location.horizontal_accuracy_m,gnss_available:true,network_available:!!s.clocks.network,actual_phone_pointing:{above_horizon:p.alt_deg>0,alt_deg:+p.alt_deg.toFixed(2),heading_is_magnetic_not_true:true,eligible_as_camera_axis:false},target_status:{name:"M31",alt_deg:+tp.alt_deg.toFixed(2),above_horizon:tp.alt_deg>0,utc_model:"GNSS UTC approx UT1, J2000 coordinates, no refraction/precession",reference_only:true},rows,scope:"ideal rigid fit of synthetic pinhole field, no hardware or camera orientation; no raw location or raw attitude"};console.log(JSON.stringify(out,null,2));}catch(e){console.error(e.message);process.exitCode=1}})}).on("error",()=>process.exitCode=1);
