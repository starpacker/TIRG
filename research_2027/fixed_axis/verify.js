// Node.js, no packages. Summarize every row, including unphysical signed values.
(function(){
"use strict";
function check(cond,label){if(!cond) throw Error(label);}
function close(x,y){check(Math.abs(x-y)<=2e-9*(1+Math.abs(y)),[x,y].join(" != "));}
function parse(csv){
  const [labels,...lines]=csv.trim().split(/\r?\n/),names=labels.split(",");
  return lines.map(line=>{
    const r=line.split(",");
    check(r.length===names.length,"width");
    const obj={};
    names.forEach((k,i)=>{
      if(k==="group") obj[k]=r[i];
      else {check(r[i]!==""&&Number.isFinite(+r[i]),"number"); obj[k]=+r[i];}
    });
    return obj;
  });
}
const avg=v=>v.reduce((x,y)=>x+y,0)/v.length;
const rms=v=>Math.sqrt(avg(v.map(x=>x*x)));
const fmt=x=>+x.toPrecision(8);
function stats(rows){
  const err=(x,s)=> (s-x.ref)/(x.ref||1);
  const v=rows.map(x=>err(x,x.raw));
  return {count:v.length,rmse:fmt(rms(v)),bias:fmt(avg(v)),mae:fmt(avg(v.map(Math.abs))),
    clipped:fmt(rms(rows.map(x=>err(x,Math.max(0,x.raw))))),
    negative:rows.filter(x=>x.raw<0).length,
    hit10:rows[0].ref?v.filter(e=>Math.abs(e)<=.1).length:null,
    paired:fmt(rms(rows.map(x=>(x.raw-x.coarse)/(x.ref||1)))),
    fallback:rows.reduce((s,r)=>s+r.fail+r.fail_c,0),
    gammaPos:rows.filter(x=>x.gamma>0).length,
    gammaRange:[fmt(Math.min(...rows.map(x=>x.gamma))),fmt(Math.max(...rows.map(x=>x.gamma)))],
    signedRange:[fmt(Math.min(...rows.map(x=>x.raw))),fmt(Math.max(...rows.map(x=>x.raw)))]};
}
function report(ringCSV,cubeCSV,staticJSON){
  const ring=parse(ringCSV),cube=parse(cubeCSV),s=JSON.parse(staticJSON);
  check(ring.length===60&&cube.length===28&&s.count===16384,"sizes");
  close(s.J,1.7+1.6*s.U); close(s.radius,Math.sqrt(2/(.8**2*27*s.count*.05)));
  close(s.Jlo,s.J-1.6*s.radius);close(s.Jhi,s.J+1.6*s.radius);
  const refs={A:5.057213644878,B:2.806095863055,C:7.696324938025,D:0};
  const summary={ring:{},cube:{}};
  ring.forEach((r,i)=>{
    check(r.seed===2027010401+i && r.group===(i<12?"A":i<36?"B":i<48?"C":"D"),"ring order");
    close(r.gamma,r.q6**2/r.q0-r.q12);
    close(r.J,r.m+2*r.k+4*r.u*r.U0);
    close(r.raw,r.fail?0:2*r.J*(r.U0/r.I-r.D));
    r.ref=refs[r.group];close(r.true_s,r.ref); check(r.rev<1e-8,"reversal");
  });
  for(const g of ["A","B","C","D","ABC"]) summary.ring[g]=stats(ring.filter(x=>g.includes(x.group)));
  summary.reverseMax=Math.max(...ring.map(x=>x.rev));
  const B=ring.filter(x=>x.group==="B");
  for(const n of [2,4]){
    const pooled=[];
    for(let i=0;i<B.length;i+=n) pooled.push(avg(B.slice(i,i+n).map(x=>x.raw))/refs.B-1);
    summary["pooled"+n]=fmt(rms(pooled));
  }
  cube.forEach((r,i)=>{
    check(r.seed===2027011001+i&&r.b===(i<12?.7:i<20?.35:0),"cube order");
    close(r.J,r.M+6*r.K+4*r.U*r.U0);
    close(r.raw,r.fail?0:2*r.J*(r.U0/r.integral-r.diff));
    r.ref=2*s.J*r.b**2/.85;
  });
  for(const b of [.7,.35,0]){
    const subset=cube.filter(x=>x.b===b),ref=subset[0].ref;
    const sub=summary.cube[String(b)]={ref,...stats(subset)};
    if(b>0){
      // Squared relative error is convex in inverse reference value.
      const raw=subset.map(x=>x.raw);
      const lo=2*s.Jlo*b*b/.85,hi=2*s.Jhi*b*b/.85;
      const opt=avg(raw.map(x=>x*x))/avg(raw);
      const scores=[lo,hi,Math.min(hi,Math.max(lo,opt))].map(t=>rms(raw.map(v=>v/t-1)));
      sub.staticBand=[fmt(Math.min(...scores)),fmt(Math.max(...scores))];
    }
  }
  return summary;
}

// Second implementation of the readout using a Gram matrix for (x, sum-neighbors, r^2 x),
// Hermite recurrence, Cholesky, and direct quadratic interpolant integrals per panel.
function separate(y,n,nbr,stride=1) {
  const q=nbr[0].length,V=.4**2,L=y.length,T=L/n;
  const z=new Float64Array(L),h3=z.slice();
  let a=0,b=0,c=0,d=0,e=0,f=0;
  for(let i=0;i<L;i++){
    const x=y[i],j=i%n;
    for(const k of nbr[j]) z[i]+=y[i-j+k];
    const H=[1,x];
    for(let t=1;t<6;t++) H.push(x*H[t]-V*t*H[t-1]);
    h3[i]=H[3]*4/3;
    a+=H[2]; b+=x*z[i]; c+=4*H[4]/3;
    d+=z[i]**2-q*V; e+=z[i]*h3[i]; f+=H[6]*8/5;
  }
  const A=Math.sqrt(a/L),B=b/L/A,C=c/L/A,E=Math.sqrt(d/L-B*B),
        F=(e/L-B*C)/E,G=Math.sqrt(f/L-C*C-F*F);
  const p=1/A,r=-B*p/E,t=(4*a/L-C*p-F*r)/G;
  const u=t/G,k=(r-F*u)/E,m=(p-B*k-C*u)/A;
  const J=p*p+r*r+t*t,force=y.map((x,i)=>m*x+k*z[i]+u*h3[i]);
  const R=[1],U=[a/L];
  for(let s=1;s<=32/stride;s++){
    let v=0,w=0;
    for(let j=0;j<n;j++) for(let t=0;t<T-s;t++){
      const i=n*t+j,l=i+s*n;
      v+=force[i]*y[l]+force[l]*y[i]; w+=y[i]*y[l];
    }
    R.push(v/2/(T-s)/n); U.push(w/(T-s)/n);
  }
  const D=(8/stride)*((U[0]-U[1])+(U[0]-2*U[1]+U[2])/2+(U[0]-3*U[1]+3*U[2]-U[3])/3);
  let I=0;
  for(let j=1;j<32/stride;j+=2) I+=(2*R[j]+(R[j+1]+R[j-1]-2*R[j])/3)*stride/8;
  return {J,I,D,raw:2*J*(U[0]/I-D),m:m+q*k,k:-k,u};
}
function test(axis,cube){
  function matrix(i,j){return cube.kernel(x=>x)[i*27+j];}
  for(let i=0;i<27;i++){
    check(new Set(cube.nbr[i]).size===6 && !cube.nbr[i].includes(i),"neighbors");
    for(let j=0;j<27;j++){
      close(matrix(i,j),i===j?1.7:cube.nbr[i].includes(j)?-.15:0);
      for(let r=0;r<4;r++) for(let s=0;s<4;s++){
        let a=0;
        for(let k=0;k<27;k++) a+=cube.P[r][27*i+k]*cube.P[s][27*k+j];
        close(a,r===s?cube.P[r][27*i+j]:0);
      }
    }
  }
  const graph=Array.from({length:9},(_,i)=>[(i+1)%9,(i+8)%9]);
  for(const par of Object.values(axis.sets)){
    const op=axis.operators(par),A=op.linear(1/32),B=op.linear(1/16);
    const y=op.zero(),z=op.zero(),r=op.zero(),zero=op.zero(),traj=op.zero();
    let err=0;
    for(let i=0;i<18;i++) {
      y.fill(0);y[i]=1;A.apply(y,zero,z);A.apply(z,zero,r);B.apply(y,zero,traj);
      for(let j=0;j<18;j++) err=Math.max(err,Math.abs(r[j]-traj[j]));
    }
    close(err,0);
    for(let t=0;t<9;t++){
      const w=2*Math.PI*t/9,l=par[0]+2*par[1]*(1-Math.cos(w));
      function noise(H){return Array.from(H.Q.slice(0,9)).reduce((s,x,j)=>s+x*Math.cos(j*w),0);}
      close(noise(B)**2,(1+Math.exp(-par[3]*l/16))*noise(A)**2);
      close(noise(A)**2,-Math.expm1(-par[3]*l/16)/l);
    }
    const x=op.gibbs(axis.normal(763)),q=x.slice();
    op.onsite(x,.08);op.onsite(x,.11);op.onsite(q,.19);
    x.forEach((v,j)=>close(v,q[j]));
    // Algebraic identity for the nonlinear flow at the sensitivity-zero time.
    if(par[4]){
      let lo=0,hi=Math.PI/2;
      for(let j=0;j<80;j++){
        const t=(lo+hi)/2;
        if(1/Math.tan(t)>par[4]/par[3]*Math.expm1(2*par[3]*t/par[4]))lo=t;
        else hi=t;
      }
      const a=Math.exp(2*par[3]*lo/par[4]),t=(a-1)/(2*par[3]*par[2]);
      function real(x,y){const r=op.zero();r[0]=x;r[1]=y;op.onsite(r,t);return r[0];}
      const h=1e-5;
      close((real(1+h,0)-real(1-h,0))/(2*h),0);
      close((real(1,h)-real(1,-h))/(2*h),-Math.sin(lo)/Math.sqrt(a));
    }
    const s=axis.simulate(par,30194,1536).fine;
    const obs=axis.observe(s),alt=separate(s,9,graph);
    for(const key of Object.keys(alt))close(obs[key],alt[key]);
  }
  // A static product input: deliberately not a sample of the true cube dynamics.
  const rng=axis.normal(417),s=Float64Array.from({length:27*4096},()=>rng());
  for(const stride of [1,2]) {
  const x=cube.analyze(s,stride),y=separate(s,27,cube.nbr,stride);
  for(const [k,v] of Object.entries({M:"m",K:"k",U:"u",J:"J",integral:"I",diff:"D",raw:"raw"}))
    close(x[k],y[v]);
  }
  return true;
}
const api={parse,report,test,separate};
if(typeof module!=="undefined"&&typeof require==="function"){
  module.exports=api;
  if(require.main===module){
    const fs=require("fs"),read=name=>fs.readFileSync(name,"utf8");
    test(require("./axis.js"),require("./cube.js"));
    const out=report(read("films.csv"),read("cubes.csv"),read("static.json"));
    console.log(JSON.stringify(out,null,2));
  }
}
return api;
})()
