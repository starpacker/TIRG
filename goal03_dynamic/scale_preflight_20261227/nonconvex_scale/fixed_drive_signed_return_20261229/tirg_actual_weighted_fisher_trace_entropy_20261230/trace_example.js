// Exact BigInt rational dual allocation illustration, no physical data.
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return {n:n/g,d:d/g}};
const dec=s=>{s=String(s);let [a,b=""]=s.split(".");return F(BigInt((a||"0")+b),10n**BigInt(b.length))};
const add=(a,b)=>F(a.n*b.d+b.n*a.d,a.d*b.d),neg=a=>F(-a.n,a.d),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a.n*b.n,a.d*b.d),div=(a,b)=>F(a.n*b.d,a.d*b.n),cmp=(a,b)=>a.n*b.d-b.n*a.d;
const sqrtInt=x=>{if(x<2n)return x;let y=1n<<BigInt((x.toString(2).length+1)>>1);while(true){let z=(y+x/y)>>1n;if(z>=y)return y;y=z}};
const scale=10n**12n,rootLo=a=>F(sqrtInt(a.n*scale*scale/a.d),scale),rootHi=a=>add(rootLo(a),F(1,scale));
const Lambda=dec(".0975"),Y=dec("9.853"),Gu=dec(".526"),n=dec("4.189"),n2=dec("2.514");
const B=add(mul(F(9),n2),mul(n,Lambda));
const M=1024n,eps=F(1,100000),shrink=sub(F(1),mul(F(2),eps)),pi=dec("3.14159");
let results=[];
for(const [name,lam] of [["J",dec(".014")],["g",dec(".013")]]){
 let dual=0n,naive=0n;
 for(let i=1n;i<=M;i++){
  let r=add(F(i,M),mul(F(2),eps)),h=mul(F(9),mul(r,r)),x=add(h,Lambda);
  let c=div(add(x,rootHi(add(add(mul(x,x),div(Y,F(36))),mul(mul(dec(".0144"),Gu),h)))),F(2));
  let w=name==="J"?F(1):mul(F((i-1n)**2n,M*M),mul(shrink,shrink));
  let vol=mul(mul(div(mul(F(4),pi),F(3)),F(i**3n-(i-1n)**3n,M**3n)),mul(shrink,mul(shrink,shrink)));
  let term=cmp(mul(lam,mul(c,c)),w)<=0n?add(div(w,c),mul(lam,c)):mul(F(2),rootLo(mul(w,lam)));
  let v=mul(vol,term);dual+=v.n*scale/v.d;let b=mul(vol,div(w,c));naive+=b.n*scale/b.d;
 }
 const result=sub(F(dual,scale),mul(lam,B));
 if(cmp(result,F(naive,scale))<=0n)throw Error("nonpositive improvement");
 results.push({name,dual:result.n.toString()+"/"+result.d.toString(),approx:Number(result.n)/Number(result.d),naive:Number(naive)/Number(scale)})
}
console.log(JSON.stringify(results,null,2));
