// 3x3x3 periodic M2, Node.js. Only the normal variate stream is shared with axis.js.
(function(normal){
"use strict";
const n=27,q=6,m=.8,k=.15,u=.4,D=.85,dt=.125;
const zeros=()=>new Float64Array(2*n);
const dirs=[1,3,9];
const digit=(i,d)=>Math.floor(i/d)%3;
const nbr=Array.from({length:n},(_,i)=>dirs.flatMap(d=>[1,2].map(s=>
  i+d*((digit(i,d)+s)%3-digit(i,d)))));
// Real spectral projectors. Each 3-cycle has eigenvalues 0,3,3.
const P=Array.from({length:4},()=>new Float64Array(n*n));
for(let i=0;i<n;i++) for(let j=0;j<n;j++) for(let mask=0;mask<8;mask++){
  let prod=1,r=0;
  for(let a=0;a<3;a++){
    const high=(mask>>a)&1;
    prod*=high?Number(digit(i,dirs[a])===digit(j,dirs[a]))-1/3:1/3;
    r+=high;
  }
  P[r][n*i+j]+=prod;
}
function kernel(f){
  const H=new Float64Array(n*n);
  for(let r=0;r<4;r++) {
    const c=f(m+3*r*k);
    for(let i=0;i<H.length;i++) H[i]+=c*P[r][i];
  }
  return H;
}
function mat(H,x,out) {
  for(let i=0;i<2*n;i++) {
    let a=0,base=(i%n)*n,offset=i<n?0:n;
    for(let j=0;j<n;j++) a+=H[base+j]*x[offset+j];
    out[i]=a;
  }
}
const G=kernel(l=>1/Math.sqrt(l+u));
function init(rng){
  const x=zeros(),z=zeros();
  while(true){
    for(let i=0;i<2*n;i++) x[i]=rng();
    mat(G,x,z);
    let d=0;
    for(let i=0;i<n;i++) d+=(z[i]*z[i]+z[i+n]*z[i+n]-1)**2;
    if(rng.uniform()<=Math.exp(-u*d/4)) return z;
  }
}
function benchmark(){
  const rng=normal(2027012001), count=16384;
  let s=0,t=0;
  for(let j=0;j<count;j++){
    const z=init(rng);
    let a=0; for(let i=0;i<2*n;i++) a+=z[i]*z[i];
    a/=2*n; s+=a; t+=a*a;
  }
  const U=s/count, J=m+q*k+4*u*U;
  const se=Math.sqrt((t-count*U*U)/(count-1)/count);
  const radius=Math.sqrt(2/(m*m*n*count*.05));
  return {count,U,se,radius,J,Jlo:J-4*u*radius,Jhi:J+4*u*radius};
}
function movie(b,seed,frames=8888){
  const rand=normal(seed), read=normal(seed^0x70b86034);
  const h=dt/4,z=init(rand),w=z.slice(),e=zeros(),g=zeros(),e2=zeros(),tmp=zeros();
  const rootQ=kernel(l=>Math.sqrt(-Math.expm1(-2*l*D*h)/l));
  function kick(out) {
    for(let i=0;i<2*n;i++) tmp[i]=rand();
    mat(rootQ,tmp,out);
  }
  function ou(t){
    const A=kernel(l=>Math.exp(-D*t*l)*Math.cos(b*t*l));
    const B=kernel(l=>Math.exp(-D*t*l)*Math.sin(b*t*l));
    return function(x,add,dest){
      for(let i=0;i<n;i++){
        let r=add[i],s=add[i+n];
        for(let j=0;j<n;j++) {
          const a=A[n*i+j],c=B[n*i+j];
          r+=a*x[j]-c*x[j+n]; s+=c*x[j]+a*x[j+n];
        }
        tmp[i]=r; tmp[i+n]=s;
      }
      dest.set(tmp);
    };
  }
  function local(x,t){
    for(let i=0;i<n;i++){
      const a=x[i],c=x[i+n],log=.5*Math.log1p(2*D*t*u*(a*a+c*c));
      const phase=b/D*log, R=Math.exp(-log), A=R*Math.cos(phase),B=R*Math.sin(phase);
      x[i]=A*a-B*c; x[i+n]=B*a+A*c;
    }
  }
  const small=ou(h),big=ou(2*h);
  const y=new Float64Array(n*frames),v=y.slice();
  for(let t=0;t<frames;t++){
    for(let i=0;i<n;i++){
      const noise=.4*read();
      y[t*n+i]=z[i]+noise; v[t*n+i]=w[i]+noise;
    }
    if(t===frames-1) break;
    local(z,h/2); local(w,h);
    for(let r=0;r<2;r++){
      kick(e); kick(g);
      small(e,g,e2); big(w,e2,w); local(w,r?h:2*h);
      small(z,e,z); local(z,h); small(z,g,z); local(z,r?h/2:h);
    }
  }
  return [y,v];
}
// The data analysis below uses only the graph, timestamps, noise level and real pixels.
function analyze(y,cadence=1){
  if(cadence!==1&&cadence!==2) throw Error("cadence");
  const panels=32/cadence, pitch=dt*cadence;
  const L=y.length,V=.4**2;
  let A=0,B=0,C=0,E=0,F=0,G6=0;
  const neigh=new Float64Array(L),third=neigh.slice(),clip=neigh.slice();
  for(let i=0;i<L;i++){
    const j=i%n;
    let l=0; for(const a of nbr[j]) l+=y[i-j+a];
    const x=y[i],t=x*x,p=t-V,r=q*x-l;
    neigh[i]=r; third[i]=4*x*(t-3*V)/3;
    clip[i]=Math.min(2,Math.max(-2,x));
    const fourth=4*(t*p-5*V*t+3*V*V)/3;
    A+=p; B+=x*r-q*V; C+=fourth;
    E+=r*r-(q*q+q)*V; F+=q*fourth-l*third[i];
    G6+=1.6*(t*t*t-15*V*t*t+45*V*V*t-15*V*V*V);
  }
  A/=L; B/=L; C/=L; E/=L; F/=L; G6/=L;
  const a=E*G6-F*F,b=C*F-B*G6,c=B*F-C*E,d=A*G6-C*C,e=B*C-A*F,f=A*E-B*B;
  const det=A*a+B*b+C*c;
  const bad=!(Math.abs(det)>1e-12);
  const M=bad?0:(a+q*b+4*A*c)/det,K=bad?0:(b+q*d+4*A*e)/det,U=bad?0:(c+q*e+4*A*f)/det;
  const J=M+q*K+4*A*U;
  const force=new Float64Array(L);
  for(let i=0;i<L;i++) force[i]=M*y[i]+K*neigh[i]+U*third[i];
  function corr(v,w,lag){
    let s=0,t=lag*n;
    for(let i=t;i<L;i++) s+=v[i-t]*w[i];
    return s/(L-t);
  }
  const diff=(11*A-18*corr(y,y,1)+9*corr(y,y,2)-2*corr(y,y,3))/(6*pitch);
  let integral=1;
  for(let i=1;i<=panels;i++){
    const midpoint=(corr(force,y,i)+corr(y,force,i))/2;
    integral+=(i===panels?1:(i%2===1?4:2))*midpoint;
  }
  integral*=pitch/3;
  const gamma=corr(clip,clip,6/cadence)**2/corr(clip,clip,0)-corr(clip,clip,12/cadence);
  const fail=Number(bad||!(integral>0));
  return {M,K,U,J,U0:A,diff,integral,raw:fail?0:2*J*(A/integral-diff),gamma,fail};
}
function run(i) {
  if(!Number.isInteger(i)||i<0||i>=28) throw Error("index");
  const b=i<12?.7:i<20?.35:0,seed=2027011001+i;
  const [x,y]=movie(b,seed), r=analyze(x),s=analyze(y);
  const row={b,seed,...r,coarse:s.raw,fail_c:s.fail};
  if(!Object.values(row).every(Number.isFinite)) throw Error("nonfinite");
  return row;
}
const api={benchmark,run,analyze,P,nbr,kernel,movie};
if(typeof module!=="undefined" && typeof require==="function"){
  module.exports=api;
  if(require.main===module){
    if(process.argv.includes("--static")) process.stdout.write(JSON.stringify(benchmark(),null,2)+"\n");
    else process.stdout.write(require("./axis.js").csv(Array.from({length:28},(_,i)=>run(i))));
  }
}
return api;
})(typeof require==="function"?require("./axis.js").normal:normalStream)
