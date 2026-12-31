// Independent exact rational check of the one-sided second-derivative stencil.
// node check_stencils.js; no physical data or integration.
const results=[];
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n}
function f(a,b=1n){if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
function add(a,b){return f(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function mul(a,b){return f(a[0]*b[0],a[1]*b[1])}
for(let p=1;p<=6;p++){
 const n=p+2, weights=[];
 for(let j=0;j<n;j++){
  let poly=[1n], denom=1n;
  for(let k=0;k<n;k++){
   if(k===j)continue;
   let next=Array(poly.length+1).fill(0n);
   poly.forEach((x,l)=>{next[l]-=BigInt(k)*x;next[l+1]+=x});
   poly=next;denom*=BigInt(j-k);
  }
  weights.push(f(2n*poly[2],denom));
 }
 for(let k=0;k<n;k++){
  let sum=weights.map((w,j)=>mul(w,f(BigInt(j)**BigInt(k)))).reduce(add,f(0n));
  if(sum[0]!== (k===2?2n:0n)||sum[1]!==1n)throw Error("moment check");
 }
 results.push({p,weights:weights.map(w=>w[0]+"/"+w[1]),checked:n});
}
console.log(JSON.stringify({checking:"BigInt exact Lagrange polynomial second derivative; 33 rational moment constraints",results},null,2));
