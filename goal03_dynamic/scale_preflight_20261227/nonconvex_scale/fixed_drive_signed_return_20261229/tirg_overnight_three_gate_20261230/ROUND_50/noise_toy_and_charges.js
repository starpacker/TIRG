"use strict";
// Algebraic toy, not TIRG simulation: reversible-coordinate sign flip in a zero-mean Gaussian.
// S covariance offdiag +/-rho, E=S+independent nu. Add t I noise to BOTH S,E.
function trinvP(A,B) {
  const [a,b,c]=A,[d,e,f]=B, det=d*f-e*e;
  return (f*a+d*c-2*e*b)/det;
}
function calc(rho,nu,t){
  let lp=1+rho,lm=1-rho;
  let A=[lp+t,lp,lp+nu+t],B=[lm+t,lm,lm+nu+t];
  let full=.5*(trinvP(A,B)+trinvP(B,A)-4);
  let shared=.5*((lp+t)/(lm+t)+(lm+t)/(lp+t)-2);
  return {t,full,shared,extra:full-shared};
}
function bidegrees(m,limit=10){
 const a=[];
 for(let r=0;r<=limit;r++)for(let s=1;s<=limit-r;s++){
  let ks=[];
  for(let k=-s;k<=s;k++)if((s-Math.abs(k))%2===0){
   let req=(1+m)*Math.abs(k);if(r>=req&&(r-req)%2===0)ks.push(k);
  }
  if(ks.length && r+s>=3)a.push({r,s,ks});
 }
 return a;
}
const out={scope:"synthetic Gaussian algebra and exact integer charge enumeration; no physical samples",
  heat_toy:[0,.01,.1,.3,1,3,10,100].map(t=>calc(.5,.3,t)),
  A:bidegrees(2,6),B:bidegrees(1,6)};
console.log(JSON.stringify(out,null,2));