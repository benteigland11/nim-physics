// Cycle 337 quasi-static free-pivot solver (TypeScript, run in the bot TS cell). One track at ys=-B/2, belt +vb,
// uniform pressure, firm mu=0.8, 11 t, L 2.67, B 2.2, b 0.38. Steady state: longitudinal couple = lateral-shear moment.
// Laws: coulomb; wc_dir_u (Wong-Chiang: stress opposite sliding velocity, magnitude mu p (1-exp(-|j|/K)), j = vector integral of slip);
// wc_path (magnitude from path length); janosi_vec (direction -j, Note 336 prototype); bristle (engine plasticShearStep).
const L=2.67, B=2.2, b=0.38, W=11000*9.81, mu=0.8, p=(W/2)/(b*L), ys=-B/2;
type Law="coulomb"|"wc_dir_u"|"wc_path"|"janosi_vec"|"bristle";
function track(law:Law, K:number, vb:number, w:number){
  const N=80, S=120; let fx=0, my=0; const tm=mu*p;
  for(let q=0;q<N;q++){
    const d=(q+0.5)*L/N; const x=L/2-d; const dt=d/vb/S;
    let jx=0,jy=0,path=0,zx=0,zy=0;
    const ux=(-w*ys)-vb;
    for(let k=0;k<S;k++){
      const xs=L/2-(k+0.5)*d/S; const uy=w*xs; const sp=Math.hypot(ux,uy);
      jx+=ux*dt; jy+=uy*dt; path+=sp*dt;
      const dec=Math.exp(-sp*dt/K); zx=zx*dec+ux/sp*(1-dec); zy=zy*dec+uy/sp*(1-dec);
    }
    const uy=w*x, sp=Math.hypot(ux,uy);
    let tx=0,ty=0;
    if(law==="coulomb"){tx=-tm*ux/sp;ty=-tm*uy/sp;}
    else if(law==="wc_dir_u"){const m=tm*(1-Math.exp(-Math.hypot(jx,jy)/K));tx=-m*ux/sp;ty=-m*uy/sp;}
    else if(law==="wc_path"){const m=tm*(1-Math.exp(-path/K));tx=-m*ux/sp;ty=-m*uy/sp;}
    else if(law==="janosi_vec"){const jm=Math.hypot(jx,jy);const m=tm*(1-Math.exp(-jm/K));tx=-m*jx/jm;ty=-m*jy/jm;}
    else {tx=-tm*zx;ty=-tm*zy;}
    const A=b*L/N; fx+=tx*A; my+=x*ty*A;
  }
  return {fx,my};
}
function solve(law:Law,K:number,vb=0.6){
  let lo=1e-6, hi=vb/(B/2)*0.999999;
  const net=(w:number)=>{const r=track(law,K,vb,w);return r.my-ys*r.fx;};
  const s0=Math.sign(net(lo));
  for(let i=0;i<34;i++){const m=(lo+hi)/2; if(Math.sign(net(m))===s0) lo=m; else hi=m;}
  const w=(lo+hi)/2, r=track(law,K,vb,w);
  return `w=${w.toFixed(4)} slip=${(1-w*B/2/vb).toFixed(4)} ratio=${(Math.abs(2*r.my)/(mu*W*L/4)).toFixed(4)} torque=${(Math.abs(r.fx)*0.3).toFixed(0)}`;
}
var solveP = solve;
const t0=performance.now();
for (const law of ["coulomb","bristle","janosi_vec"] as Law[]) for (const K of [0.005,0.025,0.1]) console.log(law,"K="+K,solve(law,K));
console.log("ms",performance.now()-t0);