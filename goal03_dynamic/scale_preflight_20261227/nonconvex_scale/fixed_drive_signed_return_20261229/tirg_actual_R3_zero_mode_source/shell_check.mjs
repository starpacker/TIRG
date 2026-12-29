// Exact rational original R3 Gaussian-comparison moments, no physical sample.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a||1n};
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)}mul(x){return new Q(this.a*x.a,this.b*x.b)}div(x){return new Q(this.a*x.b,this.b*x.a)}sq(){return this.mul(this)}str(){return this.a+"/"+this.b}}
const q=(a,b=1)=>new Q(a,b),D=(s)=>{let x=s.split("."),t=x[1]??"";return q(BigInt(x[0]+t),10n**BigInt(t.length))},S=10n**30n;
function isqrt(x){if(x<0n)throw Error("neg");if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
function sqrtlo(x){return q(isqrt(x.a*S*S/x.b),S)}
function sqrthi(x){let n=isqrt(x.a*S*S/x.b);return q(n+(n*n*x.b<x.a*S*S?1n:0n),S)}
const N=10n**18n;function fmt(x,up){let n=x.a*N/x.b;let rem=x.a*N%x.b;if(up&&rem>0n)n++;if(!up&&rem<0n)n--;let sign=n<0n?"-":"";n=n<0n?-n:n;return sign+(n/N)+"."+(n%N).toString().padStart(18,"0")}
const S0=[D(".3022081073"),D(".3797304730")],S1=[D(".083712"),D(".083830")],S2=[D(".04531677"),D(".05005727")],S5=[D(".02005082"),D(".02165472")];
const gap=(x,y)=>x.div(y).sub(q(1)),f=(x,y)=>q(1).div(q(9).mul(x)).sub(y.div(x.sub(y))),cmp=(x,y)=>x.a*y.b<y.a*x.b;let monotonic=cmp(q(1).sub(S1[0].div(S0[1])).sq(),q(9).mul(S1[0]));if(!monotonic)throw Error("monotonicity");
let lo=f(S0[0],S1[1]),hi=f(S0[1],S1[0]),Dmax=D(".028213065495101002");
let rows=[];for(const [i,j,A,B] of [[0,9,S0,S1],[9,18,S1,S2],[9,45,S1,S5],[18,45,S2,S5]]){let rlo=gap(A[0],B[1]),rhi=gap(A[1],B[0]),mlo=q(j-i).div(rhi).sub(q(i)),mhi=q(j-i).div(rlo).sub(q(i));let xlo=q(1).div(sqrthi(mhi)),xhi=q(1).div(sqrtlo(mlo));rows.push({shells:[i,j],m2:[fmt(mlo,false),fmt(mhi,true)],xi:[fmt(xlo,false),fmt(xhi,true)]})}
console.log(JSON.stringify({scope:"original R3 inherited static intervals, diagnostic nonzero shells not gate redefinition",rows,delta_over_r:[fmt(lo,false),fmt(hi,true)],D_plus_delta_over_r:[fmt(lo.sub(Dmax),false),fmt(hi.add(Dmax),true)],monotonic_verified:monotonic},null,2));