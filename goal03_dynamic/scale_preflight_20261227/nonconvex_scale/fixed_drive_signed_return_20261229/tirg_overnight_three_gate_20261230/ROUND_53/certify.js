"use strict";
// Actual archived R3 A pure quartic, B pure cubic; exact rational measurement algebra.
// No physical samples/confirmations or changed actual camera.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c;}return a||1n;}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}let g=gcd(n,d);this.n=n/g;this.d=d/g;}add(x){return new F(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return this.add(new F(-x.n,x.d))}mul(x){return new F(this.n*x.n,this.d*x.d)}div(x){return new F(this.n*x.d,this.d*x.n)}sq(){return this.mul(this)}cmp(x){let z=this.n*x.d-x.n*this.d;return z<0n?-1:z>0n?1:0}str(){return this.n+"/"+this.d}f(){return Number(this.n)/Number(this.d)}}
const D=s=>{let neg=s.startsWith("-");if(neg)s=s.slice(1);let[a,b=""]=s.split(".");return new F((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length));},I=n=>new F(n),O=I(1),Z=I(0);
const h=D(".004"),TA=D(".0000091726983420694"),WA=h.mul(TA),WB=D(".000004985072388");
const va=D(".0007476619160650642"),vb=D(".00043839161449976796"),vc=D(".0002236587457687685"),pA=va.mul(vb.sq()).mul(vc),pB=va.mul(vb).mul(vc);
const KA=I(4).mul(WA.sq()).div(pA);
if(KA.cmp(D(".16755"))<=0)throw Error("A coefficient");
const KBc=I(8).mul(WB.sq()).div(pB);
// Gaussian polynomial T = sum of 4 adjacent c-single placements minus reversed.
// A uses Re[z_a z_c conj(z_b)^2]; quadratic trace terms in b cancel.
const mono=[];
for(let f=0;f<4;f++)for(let rev=0;rev<2;rev++){
 let fa=rev?f+1:f,fb=fa,fc=rev?f:f+1,s=rev?-1n:1n;
 let xa=fa*6,ya=xa+1,xb=fb*6+2,yb=xb+1,xc=fc*6+4,yc=xc+1;
 const terms=[[[xa,xc,xb,xb],1],[[xa,xc,yb,yb],-1],[[ya,yc,xb,xb],-1],[[ya,yc,yb,yb],1],[[xa,yc,xb,yb],2],[[ya,xc,xb,yb],2]];
 for(let [ids,c] of terms)mono.push({ids:ids.sort((a,b)=>a-b),c:BigInt(c)*s});
}
function moment(ids){let out=1n;for(let i=0;i<ids.length;){let j=i+1;while(j<ids.length&&ids[i]===ids[j])j++;let k=j-i;if(k%2)return 0n;for(let a=1;a<k;a+=2)out*=BigInt(a);i=j;}return out;}
const square=new Map();
for(let a of mono)for(let b of mono){let ids=a.ids.concat(b.ids).sort((x,y)=>x-y),key=ids.join(","),q=square.get(key);if(q)q.c+=a.c*b.c;else square.set(key,{ids,c:a.c*b.c});}
let m2=0n;for(let a of square.values())m2+=a.c*moment(a.ids);
if(m2!==128n)throw Error("A orthogonality norm failed");
const groups=new Map();
for(let a of square.values()){if(a.c===0n)continue;let p=0;for(let j of a.ids)p^=1<<j;if(!groups.has(p))groups.set(p,[]);groups.get(p).push(a);}
let m4=0n,pairs=0;
for(let g of groups.values())for(let a of g)for(let b of g){m4+=a.c*b.c*moment(a.ids.concat(b.ids).sort((x,y)=>x-y));pairs++;}
const kurt=new F(m4,m2*m2);let kr=1n;while(new F(kr*kr).cmp(kurt)<0)kr++;
const Afinite=KA.div(I(4).mul(new F(kr))); // Hellinger witness bound with ratio L2<=2
// fixed shared CENTER of original five-frame movie, at original calibrated noise amp eta=1.
// Conditional means of extra two endpoints; P_S=Q_S by reversal. Compare only sensor fields.
const qa=D("11.974"),qb=D("20.974"),Ca=I(2).mul(O.add(O.div(qa.mul(va)))),Cb=I(2).mul(O.add(O.div(qb.mul(vb))));
const denA=D("7.7").mul(Ca).mul(Cb.sq()),denB=D("2.2").mul(Ca).mul(Cb);
const centralA=I(16).mul(WA.sq()).div(pA.mul(denA)),centralB=I(8).mul(WB.sq()).div(pB.mul(denB));
if(centralA.cmp(D(".000000008"))<=0||centralB.cmp(D(".000024"))<=0)throw Error("central coefficients");
// Mass robustness, original engineering R3 contraction, same-noise L4 perturbed difference <=8|delta|/(1-|delta|).
const delta=D(".00000001"),d4=I(8).mul(delta).div(O.sub(delta));
const ma=D(".407").add(d4),mb=D(".307").add(d4),mc=D(".203").add(d4);
const wchange=I(2).mul(d4).mul(mb.sq().mul(mc).add(I(2).mul(ma).mul(mb).mul(mc)).add(ma.mul(mb.sq())));
const wRemain=WA.sub(wchange);
if(wRemain.cmp(Z)<=0)throw Error("A mass cubic style failed");
// Existing latent high triangle static overlap M and G bounds (actual, not measurement priors).
const Mmin=D(".000005389860272256"),Mmax=D(".000028969709809066"),Gmin=D(".0026887284485837"),Gmax=D(".0052748722896675");
const ratioProjMin=Mmin.div(Gmax).sq().div(I(2).mul(vb)),ratioProjMax=Mmax.div(Gmin).sq().div(I(2).mul(vb));
const share=D(".54"),ratioActualUpper=ratioProjMax.div(share.sq());
const out={scope:"actual original R3 archived conditional pure quartic/cubic; exact rational Gaussian measurement algebra",
  A:{rawWlower:WA.str(),rawWlowerDisplay:WA.f(),leadingLower:KA.str(),leadingDisplay:KA.f(),GaussianTnorm2:m2.toString(),GaussianTfourth:m4.toString(),kurtosis:kurt.str(),kurtosisDisplay:kurt.f(),sqrtKurtUpper:kr.toString(),parityPairs:pairs,finiteWeakLower:Afinite.str(),finiteWeakDisplay:Afinite.f()},
  centralShared:{Ca:Ca.str(),Cb:Cb.str(),A_conditional_mean_coef_lower:centralA.str(),A_display:centralA.f(),B_conditional_mean_coef_lower:centralB.str(),B_display:centralB.f()},
  mass:{delta:delta.str(),Wchange:wchange.str(),WchangeDisplay:wchange.f(),Wremaining:wRemain.str(),WremainingDisplay:wRemain.f()},
  projectedWitness:{coefficientRatioLower:ratioProjMin.str(),lowerDisplay:ratioProjMin.f(),coefficientRatioUpper:ratioProjMax.str(),upperDisplay:ratioProjMax.f(),actual_A_c_vs_B_c_upper:ratioActualUpper.str(),actualUpperDisplay:ratioActualUpper.f()}};
console.log(JSON.stringify(out,null,2));