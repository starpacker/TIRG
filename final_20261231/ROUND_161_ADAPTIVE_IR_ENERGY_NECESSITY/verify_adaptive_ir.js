// Exact rational guard for the R161 integrated adaptive-gradient energy bound.
// No data, simulation, random draws, or external dependencies. Node.js.
const q=(n,d=1n)=>[BigInt(n),BigInt(d)];
const add=([n,d],[a,b])=>[n*b+a*d,d*b];
const neg=([n,d])=>[-n,d];
const sub=(a,b)=>add(a,neg(b));
const mul=([n,d],[a,b])=>[n*a,d*b];
const div=(a,[n,d])=>mul(a,[d,n]);
const gt=(a,b)=>sub(a,b)[0]>0n;
const num=([n,d])=>Number(n)/Number(d);
const one=q(1),s=q(24,100),ds=q(657,100),r0=q(104,100),d0=q(25,2);
const B=div(d0,mul(r0,r0));
const a=k=>add(one,div(B,sub(one,mul(s,k))));
const rows=[];
for(const [beta,thresholds] of [[q(5,32),[3439,3627,4036,4375,4657]],[q(234,1000),[1188,1469,2082,2590,3013]]]){
 for(const [i,kc] of [q(78,100),q(80,100),q(85,100),q(90,100),q(95,100)].entries()){
  const k=mul(kc,kc), Q=div(a(k),k);
  const lower=div(sub(one,mul(Q,div(beta,ds))),add(one,B));
  if(!gt(lower,q(thresholds[i],100000)))throw Error("strict lower missed");
  rows.push({beta:num(beta),kc:num(kc),lower:num(lower),strict_floor:thresholds[i]/100000});
 }
}
console.log(JSON.stringify({B:num(B),rows},null,2));
