"use strict";
// Exact rational mass-perturbation envelope for original contracting R3.
// Input from existing actual bridge, no new trajectories.
const A=x=>x<0n?-x:x;function gcd(a,b){a=A(a);b=A(b);while(b){let z=a%b;a=b;b=z;}return a||1n;}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0){n=-n;d=-d;}let g=gcd(n,d);this.n=n/g;this.d=d/g;}add(x){return new F(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return this.add(new F(-x.n,x.d))}mul(x){return new F(this.n*x.n,this.d*x.d)}div(x){return new F(this.n*x.d,this.d*x.n)}sq(){return this.mul(this)}cmp(x){let k=this.n*x.d-x.n*this.d;return k<0n?-1:k>0n?1:0}abs(){return new F(A(this.n),this.d)}str(){return this.n+"/"+this.d}f(){return Number(this.n)/Number(this.d)}}
const D=s=>{let neg=s.startsWith("-");if(neg)s=s.slice(1);let[a,b=""]=s.split(".");return new F((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length));},I=n=>new F(n),O=I(1),Z=I(0),sum=a=>a.reduce((x,y)=>x.add(y),Z),prod=a=>a.reduce((x,y)=>x.mul(y),O);
const x2=D("2.16"),x4=I(8),m4=[D(".407"),D(".307"),D(".203")];
const wC=D(".000004985072388"),lam=[D(".845802208447"),D(".415205508748"),D("-1.304221062154")];
const Lfix=D(".004").mul(D(".004017864638848425287659")).add(new F(3,4).mul(D(".000011508098131048195"))).sub(D(".000000000003"));
const nv=[D(".0007476619160650642"),D(".00043839161449976796"),D(".0002236587457687685")],den=sum(lam.map(x=>x.sq())).mul(prod(nv));
function bound(delta){let a=delta.div(O.sub(delta)),d2=x2.mul(a),d4=x4.mul(a),v=m4.map(x=>x.add(d4));
 let change=I(2).mul(d2).mul(v[0].mul(v[1]).add(v[0].mul(v[2])).add(v[1].mul(v[2])));
 let comb= Lfix.sub(change.mul(sum(lam.map(x=>x.abs()))));
 let leading=comb.cmp(Z)>0?I(8).mul(comb.sq()).div(den):Z;
 // stationary density entropy sensitivity full path T=.016, reference contraction k=1.
 let Znew=x2.sq().div(O.sub(delta).sq());
 let pathKL=delta.sq().mul(Znew).mul(D(".504"));
 return {delta:delta.str(),d2:d2.str(),d4:d4.str(),cubic_change:change.str(),change_display:change.f(),
  c_sign_remaining:wC.sub(change).str(),c_sign_remaining_display:wC.sub(change).f(),combined_contrast_remaining:comb.str(),combined_display:comb.f(),lead_lower:leading.str(),lead_display:leading.f(),full_path_KL_upper:pathKL.str(),full_path_KL_display:pathKL.f()};
}
let c=bound(D(".000002")),a=bound(D(".000005"));
if(Number(c.c_sign_remaining_display)<=2.5e-6||Number(a.lead_display)<=3)throw Error("weak bound");
// Actual original R3 Chernoff/detection corollary, using exact source certificate.
const Ua=D(".000050166841455940633973"),Lo=D(".000011508098131048195"),Mo=D(".000005221195113619266");
const parts=[D(".000000274204671912634"),D(".000000004574258800880"),D(".000000000022736571934")];
const CA=Ua.div(I(4).sub(Ua)),rhoA=O.sub(Ua.div(I(4))),varA=I(2).mul(Ua).div(rhoA);
function pow(x,n){let y=O;for(let k=0;k<n;k++)y=y.mul(x);return y;}
function detection(t){let M=Mo.add(sum(parts.map((v,i)=>pow(t,i+1).sub(O).mul(v))));
 let CB=Lo.sq().div(I(2).mul(M)),gap=CB.sub(CA);
 if(gap.cmp(Z)<=0)throw Error("Chernoff gap");
 let nThreshold=varA.div(I(4).mul(gap.sq()));
 return {varianceMultiplier:t.str(),C_A_upper:CA.str(),C_A_display:CA.f(),C_B_lower:CB.str(),C_B_display:CB.f(),gap:gap.str(),gap_display:gap.f(),tilt_var_A_upper:varA.str(),tilt_var_display:varA.f(),sufficient_fixed_N_threshold:nThreshold.str(),threshold_display:nThreshold.f()};}
const det=[detection(O),detection(D("1.20"))];
// Uniform physical mass neighborhood for Chernoff ordering: Hellinger triangle and path KL.
function isqrt(n){if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const Rscale=10n**18n;
function rootBounds(x){let a=isqrt(x.n*Rscale*Rscale/x.d),lo=new F(a,Rscale),hi=new F(a+1n,Rscale);
 if(lo.sq().cmp(x)>0||hi.sq().cmp(x)<0)throw Error("sqrt bracket");return [lo,hi];}
function massChernoff(delta,t){let M=Mo.add(sum(parts.map((v,i)=>pow(t,i+1).sub(O).mul(v))));
 let hA=rootBounds(Ua.div(I(4)))[1],hB=rootBounds(Lo.sq().div(I(2).mul(M)))[0];
 let Znew=x2.sq().div(O.sub(delta).sq()),path=delta.sq().mul(Znew).mul(D(".504"));
 let hShift=rootBounds(path.div(I(2)))[1];
 let gap=hB.sub(hA).sub(I(4).mul(hShift));
 if(gap.cmp(Z)<=0)throw Error("mass Chernoff gap");
 return {mass_delta:delta.str(),max_noise_multiplier:t.str(),H_A_upper:hA.str(),H_B_lower:hB.str(),H_shift_upper:hShift.str(),strict_H_distance_gap:gap.str(),gap_display:gap.f()};}
const massDet=[massChernoff(D(".000004"),O),massChernoff(D(".00000005"),D("1.20"))];
console.log(JSON.stringify({scope:"exact rational stability of previously conditionally certified contracting R3, no physical integrations",c_leg:c,protected_combination:a,detection:det,mass_Chernoff:massDet},null,2));