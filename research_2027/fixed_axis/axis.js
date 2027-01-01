// Node.js, no packages. The observer takes only a flat sequence of sensor frames.
(function () {
"use strict";
const N=9, T=26666, dt=1/8, v=0.4**2;
const clip=x=>Math.max(-2,Math.min(2,x));

function solve(A) {
  for(let i=0;i<3;i++){
    let p=i;
    for(let l=i+1;l<3;l++) if(Math.abs(A[l][i])>Math.abs(A[p][i])) p=l;
    [A[i],A[p]]=[A[p],A[i]];
    const a=A[i][i];
    if(!(Math.abs(a)>1e-12)) return null;
    for(let j=i;j<4;j++) A[i][j]/=a;
    for(let l=0;l<3;l++) if(l!==i){
      const b=A[l][i];
      for(let j=i;j<4;j++) A[l][j]-=b*A[i][j];
    }
  }
  return A.map(r=>r[3]);
}

function observe(y) {
  const n=y.length;
  if(n%N || n<=N*32) throw Error("invalid frames");
  let a=0,b=0,c=0,e=0,g=0,h=0,q0=0;
  const nb=new Float64Array(n), cube=new Float64Array(n);
  for(let i=0;i<n;i++) {
    const j=i%N, x=y[i], t=x*x;
    const z=nb[i]=y[j===0?i+N-1:i-1]+y[j===N-1?i-N+1:i+1];
    const w=2*x-z;
    a+=t-v; b+=x*w-2*v; c+=w*w-6*v;
    cube[i]=(4/3)*x*(t-3*v);
    e+=(4/3)*(t*t-6*v*t+3*v*v);
    g+=cube[i]*z;
    h+=(8/5)*(t*t*t-15*v*t*t+45*v*v*t-15*v*v*v);
    q0+=clip(x)**2;
  }
  a/=n; b/=n; c/=n; e/=n; g=2*e-g/n; h/=n;
  const theta=solve([[a,b,e,1],[b,c,g,2],[e,g,h,4*a]]);
  const [m,k,u]=theta||[0,0,0], J=m+2*k+4*u*a;
  const f=new Float64Array(n);
  for(let i=0;i<n;i++) f[i]=(m+2*k)*y[i]-k*nb[i]+u*cube[i];
  const U=[a], V=[1];
  for(let l=1;l<=32;l++){
    let s=0,t=0;
    const d=l*N;
    for(let i=0;i<n-d;i++){
      if(l<=3) s+=y[i]*y[i+d];
      t+=y[i]*f[i+d]+f[i]*y[i+d];
    }
    if(l<=3) U.push(s/(n-d));
    V.push(t/(2*(n-d)));
  }
  function q(l){
    let s=0;
    for(let i=l*N;i<n;i++) s+=clip(y[i])*clip(y[i-l*N]);
    return s/(n-l*N);
  }
  const q6=q(6), q12=q(12), gamma=q6**2/(q0/n)-q12;
  const D=(11*a-18*U[1]+9*U[2]-2*U[3])/(6*dt);
  const I=dt/3*V.reduce((s,x,i)=>s+x*(i===0||i===32?1:i%2?4:2),0);
  const fail=Number(!theta||!(I>0));
  const raw=fail?0:2*J*(a/I-D);
  return {m,k,u,J,U0:a,D,I,raw,fail,q0:q0/n,q6,q12,gamma};
}

// Independent simulation side. xoshiro128** with SplitMix-style seed expansion.
function normal(seed) {
  let z=seed|0;
  function mix(){
    z=(z+0x9e3779b9)|0;
    let x=Math.imul(z^(z>>>16),0x21f0aaad);
    x=Math.imul(x^(x>>>15),0x735a2d97);
    return x^(x>>>15);
  }
  let a=mix(),b=mix(),c=mix(),d=mix(),saved=null;
  function uniform(){
    const p=Math.imul(b,5),r=Math.imul((p<<7)|(p>>>25),9),t=b<<9;
    c^=a; d^=b; b^=c; a^=d; c^=t; d=(d<<11)|(d>>>21);
    return ((r>>>0)+0.5)/4294967296;
  }
  function sample(){
    if(saved!==null){const x=saved; saved=null; return x;}
    let x,y,s;
    do{x=2*uniform()-1;y=2*uniform()-1;s=x*x+y*y;}while(s>=1||!s);
    const r=Math.sqrt(-2*Math.log(s)/s);
    saved=y*r; return x*r;
  }
  sample.uniform=uniform;
  return sample;
}
function operators([m,k,u,D,b]) {
  const n=2*N, zero=()=>new Float64Array(n);
  function kernel(fn) {
    const K=new Float64Array(N*N);
    for(let i=0;i<N;i++) for(let j=0;j<N;j++) for(let l=0;l<N;l++){
      const w=2*Math.PI*l/N;
      K[i*N+j]+=Math.cos(w*(i-j))*fn(m+2*k*(1-Math.cos(w)))/N;
    }
    return K;
  }
  function real(K,x,out) {
    let p=0;
    for(let i=0;i<n;i+=2) {
      let a=0,c=0;
      for(let j=0;j<n;j+=2){a+=K[p]*x[j]; c+=K[p]*x[j+1]; p++;}
      out[i]=a; out[i+1]=c;
    }
  }
  const init=kernel(l=>1/Math.sqrt(l+u)), tmp=zero();
  function gibbs(rand){
    const z=zero();
    for(;;){
      for(let i=0;i<n;i++) tmp[i]=rand();
      real(init,tmp,z);
      let s=0;
      for(let i=0;i<n;i+=2) s+=(z[i]**2+z[i+1]**2-1)**2;
      if(rand.uniform()<Math.exp(-u*s/4)) return z;
    }
  }
  function onsite(z,t) {
    for(let i=0;i<n;i+=2){
      const x=z[i],y=z[i+1],w=2*D*u*t*(x*x+y*y);
      const r=1/Math.sqrt(1+w),a=b*Math.log1p(w)/(2*D);
      const C=r*Math.cos(a),S=r*Math.sin(a);
      z[i]=C*x-S*y; z[i+1]=S*x+C*y;
    }
  }
  function linear(t){
    const R=kernel(l=>Math.exp(-D*t*l)*Math.cos(b*t*l));
    const I=kernel(l=>Math.exp(-D*t*l)*Math.sin(b*t*l));
    const Q=kernel(l=>Math.sqrt(-Math.expm1(-2*D*t*l)/l));
    function noise(out,rand) {
      for(let i=0;i<n;i++) tmp[i]=rand();
      real(Q,tmp,out);
    }
    function apply(x,eta,out) {
      let p=0;
      for(let i=0;i<n;i+=2){
        let a=eta[i],c=eta[i+1];
        for(let j=0;j<n;j+=2){
          a+=R[p]*x[j]-I[p]*x[j+1];
          c+=I[p]*x[j]+R[p]*x[j+1]; p++;
        }
        tmp[i]=a; tmp[i+1]=c;
      }
      out.set(tmp);
    }
    return {noise,apply,Q};
  }
  return {zero,gibbs,onsite,linear};
}
function simulate(params,seed,frames=T,factor=1){
  const rand=normal(seed), sensor=normal(seed^0x743c9ba1);
  const {zero,gibbs,onsite,linear}=operators(params);
  const h=dt/(4*factor), F=linear(h), C=linear(2*h);
  const z=gibbs(rand), w=z.slice(), e=zero(), g=zero(), j=zero();
  const fine=new Float64Array(N*frames), coarse=fine.slice();
  for(let t=0;t<frames;t++){
    for(let i=0;i<N;i++){
      const r=0.4*sensor();
      fine[N*t+i]=z[2*i]+r; coarse[N*t+i]=w[2*i]+r;
    }
    if(t===frames-1) break;
    onsite(z,h/2); onsite(w,h);
    for(let k=0;k<2*factor;k++){
      F.noise(e,rand); F.noise(g,rand);
      F.apply(z,e,z); onsite(z,h); F.apply(z,g,z);
      F.apply(e,g,j); C.apply(w,j,w);
      const end=k+1===2*factor;
      onsite(z,end?h/2:h); onsite(w,end?h:2*h);
    }
  }
  return {fine,coarse};
}
function backwards(y){
  const z=new Float64Array(y.length);
  for(let i=0;i<y.length;i+=N) z.set(y.subarray(i,i+N),y.length-N-i);
  return z;
}
const sets={A:[1.1,.3,.25,.7,.9], B:[.8,.45,.4,.85,.7],
            C:[1.4,.2,.15,.6,1.05], D:[1.1,.3,.25,.7,0]};
const truth={A:5.057213644878,B:2.806095863055,C:7.696324938025,D:0};
function run(i){
  if(!Number.isInteger(i)||i<0||i>=60) throw Error("index");
  const group=i<12?"A":i<36?"B":i<48?"C":"D", seed=2027010401+i;
  const {fine,coarse}=simulate(sets[group],seed);
  const a=observe(fine),c=observe(coarse),r=observe(backwards(fine));
  const rev=Math.max(...Object.keys(a).map(k=>Math.abs(a[k]-r[k])));
  const row={group,seed,true_s:truth[group],...a,coarse:c.raw,fail_c:c.fail,rev};
  if(!Object.values(row).slice(1).every(Number.isFinite)) throw Error("nonfinite");
  return row;
}
function csv(rows) {
  return [Object.keys(rows[0]).join(","),...rows.map(r=>Object.values(r).join(","))].join("\n")+"\n";
}
const api={run,csv,observe,simulate,operators,normal,sets,truth,backwards,solve};
if(typeof module!=="undefined" && typeof require==="function"){
  module.exports=api;
  if(require.main===module) process.stdout.write(csv(Array.from({length:60},(_,i)=>run(i))));
}
return api;
})()
