// M2-35: illustrative differential thermal sensitivity, not a model calibrated to S5M2.
// Run: node scripts/thermal_sensitivity.mjs ; no external packages or device I/O.
const C=[8,25,100], K=[.12,.10,.18], fan={passive:.15,active:.50};
const powers=[.25,.75,1.5], times=[300,1800,3600,7200];
const pitch=5.933, budget=.35*pitch;
function simulate(p,g,dt,mode){
 let x=[0,0,0], energy=0,loss=0, out={};
 for(let n=0;n<7200/dt;n++){
   const t=n*dt, u=mode==="exposure" && t%315>=300?0:p;
   const [c,s,b]=x, qcs=K[0]*(c-s), qcb=K[1]*(c-b), qsb=K[2]*(s-b);
   x=[c+dt*(.8*u-qcs-qcb)/C[0],s+dt*(qcs-qsb)/C[1],b+dt*(.2*u+qcb+qsb-g*b)/C[2]];
   energy+=dt*u;loss+=dt*g*b;
   if(times.includes(t+dt)){
     const stored=x.reduce((a,z,i)=>a+C[i]*z,0);
     out[t+dt]={coil:x[0],sensor:x[1],body:x[2],energy_Wh:energy/3600,energy_balance_J:energy-loss-stored};
   }
 }
 return out;
}
function run(){
 let results=[];
 for (const [fanName,g] of Object.entries(fan)) for(const p of powers) for(const mode of ["continuous","exposure"]){
   const r=simulate(p,g,1,mode), q=simulate(p,g,.5,mode);
   const err=Math.max(...times.flatMap(t=>["coil","sensor","body"].map(k=>Math.abs(r[t][k]-q[t][k]))));
   if(err>.003 || times.some(t=>Math.abs(r[t].energy_balance_J)>1e-6)) throw Error("numerical check");
   const end=r[7200], d=end.sensor, c=end.coil;
   const D=2**(d/7), noise=x=>Math.sqrt((1+x*D)/(1+x));
   const condition={
     dark_factor_q5_7_10:[5,7,10].map(q=>2**(d/q)),
     shot_noise_factor_dark_to_sky_0_1_1_10:[.1,1,10].map(noise),
     assumed_coil_drift_0_5_um_K_px:c*.5/pitch,
     first_300s_assumed_coil_drift_px:r[300].coil*.5/pitch,
     maximum_coil_coefficient_if_all_budget_allocated_um_K:budget/c,
     additional_battery_fraction_16Wh:end.energy_Wh/16,
     hypothetical_aging_factor_0_4_0_7eV:[.4,.7].map(e=>Math.exp(e/8.617333262e-5*(1/303.15-1/(303.15+c))))
   };
   results.push({fan:fanName,power_W:p,mode,times:r,dt_check_C:err,condition});
 }
 return {status:"illustrative_not_calibrated_no_hardware_pass",parameters:{C_J_K:C,K_W_K:K,body_to_air_W_K:fan,heat_split:[.8,0,.2],pitch_um:pitch,budget_um:budget},results};
}
console.log(JSON.stringify(run(),null,2));
