// Exact rational original R3 Gaussian-comparison moments, no physical sample.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a||1n};
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)}mul(x){return new Q(this.a*x.a,this.b*x.b)}div(x){return new Q(this.a*x.b,this.b*x.a)}sq(){return this.mul(this)}str(){return this.a+"/"+this.b}}
const q=(a,b=1)=>new Q(a,b),D=(s)=>{let x=s.split("."),t=x[1]??"";return q(BigInt(x[0]+t),10n**BigInt(t.length))},S=10n**30n;
function isqrt(x){if(x<0n)throw Error("neg");if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
function sqrtlo(x){return q(isqrt(x.a*S*S/x.b),S)}
function sqrthi(x){let n=isqrt(x.a*S*S/x.b);return q(n+(n*n*x.b<x.a*S*S?1n:0n),S)}
const N=10n**18n;function fmt(x,up){let n=x.a*N/x.b;let rem=x.a*N%x.b;if(up&&rem>0n)n++;if(!up&&rem<0n)n--;let sign=n<0n?"-":"";n=n<0n?-n:n;return sign+(n/N)+"."+(n%N).toString().padStart(18,"0")}
let R=3,r=D("2.974"),b=D("0.824"),sigma=D("0.4251917227372341"),tau=q(1,9);let modes=[];for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)for(let k=-3;k<=3;k++)if(i*i+j*j+k*k<=9&&i*i+j*j+k*k>0)modes.push([i,j,k]);const K=k=>9*k.reduce((s,x)=>s+x*x,0),vs=new Map(modes.map(k=>[k.join(","),q(1).div(q(R).mul(r.add(q(K(k)))))]));
let A=q(0),vA=q(0),G=q(0),vG=q(0),vC=q(0);
for(const k of modes){let v=vs.get(k.join(",")),f=q(K(k),9*R*R);A=A.add(v);vA=vA.add(q(2).mul(v.sq()));G=G.add(f.mul(v));vG=vG.add(q(2).mul(f.mul(v).sq()))}
for(const i of modes)for(const j of modes){let k=i.map((x,l)=>-x-j[l]),v=vs.get(k.join(","));if(v){vC=vC.add(q(6).mul(v).mul(vs.get(i.join(","))).mul(vs.get(j.join(","))))}}
let vq=q(1).div(q(R).mul(r)),sA=sqrthi(vA),sG=sqrthi(vG),sC=sqrthi(vC),sq=sqrthi(vq),aLo=q(9,50).mul(sqrtlo(q(3))),aHi=q(9,50).mul(sqrthi(q(3)));
let Alo=A.sub(sigma.mul(sA)),Ahi=A.add(sigma.mul(sA)),Glo=G.sub(sigma.mul(sG)),Ghi=G.add(sigma.mul(sG)),Blo=aLo.mul(Glo),Bhi=aHi.mul(Ghi),covBound=sigma.add(sigma.sq()).mul(sqrthi(vq.mul(vA))),Cbound=sigma.mul(sC),Fbound=covBound.div(q(6)).add(Cbound.div(q(18))),mLo=b.div(sqrthi(q(3))).sub(sigma.mul(sq)),mHi=b.div(sqrtlo(q(3))).add(sigma.mul(sq));
const result={scope:"true original R3 positive fixed-drive stationary density radius inherited; physical normalized psi=X/sqrt(R); no new trajectories",nonzero_real_modes:modes.length,gaussian_A:fmt(A,true),gaussian_G:fmt(G,true),gaussian_var_C:fmt(vC,true),actual_EA:[fmt(Alo,false),fmt(Ahi,true)],actual_EG:[fmt(Glo,false),fmt(Ghi,true)],actual_B:[fmt(Blo,false),fmt(Bhi,true)],actual_abs_cov_q_A_upper:fmt(covBound,true),actual_abs_EC_upper:fmt(Cbound,true),actual_abs_Fbar_upper:fmt(Fbound,true),actual_B_plus_Fbar:[fmt(Blo.sub(Fbound),false),fmt(Bhi.add(Fbound),true)],actual_m:[fmt(mLo,false),fmt(mHi,true)],actual_lambda_lower:fmt(tau.add(Alo.div(q(6))),false)};
let covAG=q(0);for(const k of modes){let v=vs.get(k.join(","));covAG=covAG.add(q(2).mul(q(K(k),9*R*R)).mul(v.sq()))}
const cmp=(x,y)=>x.a*y.b<y.a*x.b,abs=x=>x.a<0n?q(-x.a,x.b):x,max=(x,y)=>cmp(x,y)?y:x;
let m0sq=b.sq().div(q(R)),a2=q(243,2500),am0=q(9,50).mul(b);
let vD0=a2.mul(vG).add(m0sq.mul(vA).div(q(36))).sub(am0.mul(covAG).div(q(3))).add(vC.div(q(324))),vF0=vD0.add(vq.mul(vA).div(q(36))),Smin=D("0.3022081073").div(q(3)),Smax=D("0.3797304730").div(q(3));
let ds=max(abs(Smin.sub(vq)),abs(Smax.sub(vq))),VW=vq.mul(vD0).add(ds.sq().add(q(2).mul(vq.sq())).mul(vA).div(q(36)));
let cDy=aLo.mul(covAG).sub(b.div(sqrthi(q(3))).mul(vA).div(q(6))),cDyHi=aHi.mul(covAG).sub(b.div(sqrthi(q(3))).mul(vA).div(q(6))),cDyLo=aLo.mul(covAG).sub(b.div(sqrtlo(q(3))).mul(vA).div(q(6)));
let cMax=max(abs(Smin.sub(q(2).mul(vq))),abs(Smax.sub(q(2).mul(vq)))).mul(max(abs(cDyLo),abs(cDyHi))).div(q(6));
let upper=q(0),Nbin=4096;for(let j=0;j<Nbin;j++){let l=sigma.mul(q(j,Nbin)),h=sigma.mul(q(j+1,Nbin));let v=sigma.sq().sub(l.sq()).mul(VW.add(h.sq().mul(vq).mul(vF0)).add(q(2).mul(h).mul(sqrthi(vq)).mul(cMax)));upper=max(upper,v)}
let D_bound=sqrthi(upper).div(Smin);console.log(JSON.stringify({gaussian_cov_A_G:fmt(covAG,true),gaussian_F0_variance:fmt(vF0,true),gaussian_W_variance_upper:fmt(VW,true),gaussian_W_F0_cov_abs_upper:fmt(cMax,true),actual_abs_feedback_D_upper:fmt(D_bound,true),S_lower:fmt(Smin,false),S_upper:fmt(Smax,true),bins:Nbin},null,2));
