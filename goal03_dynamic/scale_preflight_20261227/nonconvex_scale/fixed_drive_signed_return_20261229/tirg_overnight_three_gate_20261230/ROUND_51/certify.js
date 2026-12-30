"use strict";
// Exact rational B triad Hermite coefficient and conservative finite-noise radius.
// All input bounds copied from original actual R3 B fixed-drive bridge and frozen detector metadata.
// No simulation. Compare archived conditional premises; no new statistical coverage.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t;}return a||1n;}
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denom");if(d<0n){n=-n;d=-d;}let g=gcd(n,d);this.n=n/g;this.d=d/g;}
 add(x){return new F(this.n*x.d+x.n*this.d,this.d*x.d)}
 neg(){return new F(-this.n,this.d)}
 sub(x){return this.add(x.neg())}
 mul(x){return new F(this.n*x.n,this.d*x.d)}
 div(x){return new F(this.n*x.d,this.d*x.n)}
 sq(){return this.mul(this)}
 cmp(x){let y=this.n*x.d-x.n*this.d;return y<0n?-1:y>0n?1:0}
 abs(){return new F(abs(this.n),this.d)}
 show(){return this.n+"/"+this.d}
 f(){return Number(this.n)/Number(this.d)}
}
const Z=new F(0),O=new F(1),I=x=>new F(x),D=s=>{let neg=s.startsWith("-");if(neg)s=s.slice(1);let[a,b=""]=s.split(".");return new F((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length))};
const sum=xs=>xs.reduce((a,b)=>a.add(b),Z),prod=xs=>xs.reduce((a,b)=>a.mul(b),O);
function expNeg(x){if(x.cmp(Z)<0||x.cmp(O)>=0)throw Error("bad exp interval");let a=O,s=O,hi,lo;for(let n=1;n<=13;n++){a=a.mul(x).div(I(n)).neg();s=s.add(a);if(n===12)hi=s;if(n===13)lo=s;}return [lo,hi];}
function max(a,b){return a.cmp(b)>0?a:b}
const h=D(".004"),L1=h.mul(D(".004017864638848425287659")),L2=D(".000011508098131048195");
const t=[new F(63861,67435),new F(197922,337175),new F(-166227,337175)];
const w=[D("-.115"),D("-.195"),D("-.92")],u=[12,21,48],theta=new F(3,4);
const vi=u.map((n,i)=>{let x=expNeg(h.mul(I(n))),y=expNeg(h.mul(I(81-n))),d=I(81-2*n);
 let lo=x[0].sub(y[1]).div(d),hi=x[1].sub(y[0]).div(d);if(lo.cmp(hi)>0)[lo,hi]=[hi,lo];
 if(lo.cmp(Z)<=0)throw Error("bad I");
 // w*h negative, division increasing on positive interval
 return [h.mul(w[i]).div(lo),h.mul(w[i]).div(hi)];
});
const lamI=t.map((a,i)=>vi[i].map(v=>a.add(theta.mul(v))));
const denUpper=sum(lamI.map(a=>max(a[0].abs(),a[1].abs()).sq()));
const contrast=L1.add(theta.mul(L2));
const minW2=contrast.sq().div(denUpper);
const nv=[D(".0007476619160650642"),D(".00043839161449976796"),D(".0002236587457687685")],nvProd=prod(nv);
// 3 legs x 4 adjacent pairs x 2 placements, orthogonal 4-monomial real Hermite tests.
const leadLower=I(8).mul(minW2).div(nvProd);
if(leadLower.cmp(D("25.72"))<0)throw Error("lead bound weaker");
// Fixed rational normalized witness for an explicit finite-radius certificate.
// Every W_i abs<=1 from archived actual fourth/second per-mode bounds (<1 each).
const lamInt=[845802208447n,415205508748n,-1304221062154n],scale=10n**12n;
const lam=lamInt.map(a=>new F(a,scale));
const err=D(".000000000001");
lam.forEach((v,i)=>{if(max(v.sub(lamI[i][0]).abs(),v.sub(lamI[i][1]).abs()).cmp(err)>0)throw Error("rounded coeff outside certified tolerance");});
const Lfixed=contrast.sub(err.mul(I(3)));
const lamNorm2=sum(lam.map(x=>x.sq()));
const fixedLead=I(8).mul(Lfixed.sq()).div(lamNorm2.mul(nvProd));
if(fixedLead.cmp(D("25.72"))<0)throw Error("fixed lead lower too weak");
// Exact Gaussian fourth moment of unnormalized witness polynomial with integer coefficient lambda*1e12.
// Mode 2 is conjugated. Frames=0..4, modes=0..2, components real,imag.
const mono=[],signs=[[0,0,0,1],[1,1,0,-1],[0,1,1,1],[1,0,1,1]];
for(let f=0;f<4;f++)for(let i=0;i<3;i++)for(let rev=0;rev<2;rev++){
 const frame=[f,f,f];frame[i]=f+1;if(rev)for(let k=0;k<3;k++)frame[k]=frame[k]===f?f+1:f;
 for(const [a,b,c,s] of signs){let ids=[frame[0]*6+a,frame[1]*6+2+b,frame[2]*6+4+c].sort((a,b)=>a-b);
 mono.push({ids,c:lamInt[i]*BigInt(s)*(rev?-1n:1n)});}
}
if(new Set(mono.map(a=>a.ids.join(","))).size!==mono.length||mono.length!==96)throw Error("nonorthogonal duplicate");
const m2=mono.reduce((s,a)=>s+a.c*a.c,0n);
if(m2!==32n*lamInt.reduce((s,x)=>s+x*x,0n))throw Error("second moment mismatch");
const square=new Map();
for(let a of mono)for(let b of mono){
 let ids=a.ids.concat(b.ids).sort((x,y)=>x-y),key=ids.join(",");
 let q=square.get(key);if(q)q.c+=a.c*b.c;else square.set(key,{ids,c:a.c*b.c});
}
const groups=new Map();
for(let a of square.values()){if(a.c===0n)continue;let p=0;for(let k of a.ids)p^=(1<<k);if(!groups.has(p))groups.set(p,[]);groups.get(p).push(a);}
function evenMoment(ids){let out=1n;for(let i=0;i<ids.length;){let j=i+1;while(j<ids.length&&ids[j]===ids[i])j++;let n=j-i;if(n%2) return 0n;for(let k=1;k<n;k+=2)out*=BigInt(k);i=j;}return out;}
let m4=0n,pairs=0;
for(let g of groups.values())for(let a of g)for(let b of g){m4+=a.c*b.c*evenMoment(a.ids.concat(b.ids).sort((x,y)=>x-y));pairs++;}
const kurt=new F(m4,m2*m2);
// choose exact conservative bound sqrt kurt <= ceil to integer
let kurtRoot=1n;while(new F(kurtRoot*kurtRoot).cmp(kurt)<0)kurtRoot++;
// Gaussian density comparison M_2 on analytic circle r=1/64, lambda=r^2/2.
const radius=new F(1,64),lambda=radius.sq().div(I(2)),sigma=D(".426"),prec=[D("11.974"),D("20.974"),D("47.974")];
const den=prod(prec.map((q,i)=>O.sub(I(20).mul(lambda).div(q.mul(nv[i])))));
if(den.cmp(Z)<=0)throw Error("bad exp bound");
const M2upper=O.add(sigma.sq()).div(den);
if(M2upper.cmp(I(4))>0)throw Error("M exceeds2");
const z2upper=I(10).mul(O.add(sigma)).mul(sum(prec.map((q,i)=>O.div(q.mul(nv[i])))));
if(z2upper.cmp(I(5000))>0)throw Error("z2");
const cLower=O.sub(I(2500).mul(radius.div(I(2)).sq()));if(cLower.cmp(new F(1,2))<=0)throw Error("c");
let r8=O;for(let i=0;i<8;i++)r8=r8.mul(radius);
const Acoef=I(128).div(r8); // I_A <= Acoef epsilon^8 for epsilon <=r/2
const Bcoef=fixedLead.div(I(4).mul(I(kurtRoot))); // I_B >= Bcoef epsilon^6
const eps=D(".000000003"); // conservative nonzero interval near zero
const boundRatio=Acoef.mul(eps.sq()).div(Bcoef);
if(boundRatio.cmp(new F(1,2))>=0)throw Error("radius too large");
// Use actual existing A KL upper at original detector amplitude, plus Mehler tail.
// Anchor r_A=1/56, norm of Mehler kernel squared under gamma is
// (1-r_A^4)^(-m/2) exp(lambda_0 ||Y_1||²).
const pow=(x,k)=>{let y=O;for(let i=0;i<k;i++)y=y.mul(x);return y;};
const rA=new F(1,56),sA=rA.sq(),lambda0=sA.div(O.add(sA)),lambdaPrime=lambda0.div(O.sub(I(2).mul(lambda0)));
const denA=prod(prec.map((q,i)=>O.sub(I(20).mul(lambdaPrime).div(q.mul(nv[i])))));
if(denA.cmp(Z)<=0)throw Error("bad Mehler tail");
const MK2pow2=pow(O.div(O.sub(sA.sq())),30).mul(pow(O.div(O.sub(I(2).mul(lambda0))),30)).mul(O.add(sigma.sq()).div(denA));
if(MK2pow2.cmp(I(49))>0)throw Error("Mehler E kernel² exceeds7");
const AoriginalUpper=D(".000050167"); // safe upward from prior actual conditional .000050166841455940633973
const AcoefMehler=I(8).mul(I(7)).mul(AoriginalUpper).div(pow(rA,8));
const epsMehler=D(".0000019");
const ratioMehler=AcoefMehler.mul(epsMehler.sq()).div(Bcoef);
if(ratioMehler.cmp(new F(1,2))>=0)throw Error("Mehler radius too large");
// Direct original protected B raw cubic witness noise-cost polynomial.
// Original A upper remains valid for ANY added common independent Gaussian noise (DPI).
const Lo=D(".000011508098131048195"),Morig=D(".000005221195113619266"),Norig=D(".000000278801667285447"),Aorig=D(".000050166841455940633973");
const td=D("1.06"),Mtd=Morig.add(pow(td,3).sub(O).mul(Norig));
const Btd=I(2).mul(Lo.sq()).div(Mtd);
if(Btd.cmp(Aorig)<=0)throw Error("direct noisy neighborhood failed");
// Archived sensor.json parts are each directed upward (upper.py: out = ceil).
const nParts=[D(".000000274204671912634"),D(".000000004574258800880"),D(".000000000022736571934")];
const td2=D("1.20"),Mtd2=Morig.add(sum(nParts.map((v,i)=>pow(td2,i+1).sub(O).mul(v))));
const Btd2=I(2).mul(Lo.sq()).div(Mtd2);
if(Btd2.cmp(Aorig)<=0)throw Error("degree-specific noisy neighborhood failed");
const result={scope:"original R3 conditional archived cubic certificate + exact Gaussian Hermite algebra. No new physical acquisition",
 protectedRows:{L1:L1.show(),L2:L2.show(),weightsInterval:vi.map(a=>a.map(f=>f.show())),dualTheta:theta.show(),denUpper:denUpper.show()},
 leadCoefficient:{minW2Lower:minW2.show(),lowerRational:leadLower.show(),lowerDisplay:leadLower.f(),fixedWitnessCoeff:lam.map(x=>x.show()),fixedLeadLower:fixedLead.show(),fixedLeadDisplay:fixedLead.f(),orthogonalMonomials:mono.length},
 normalizedWitnessFourth:{squareTerms:square.size,parityPairs:pairs,kurtosis:kurt.show(),kurtosisDisplay:kurt.f(),sqrtUpper:kurtRoot.toString()},
 finiteWeakDetector:{radius:radius.show(),M2upper:M2upper.show(),M2Display:M2upper.f(),latentSecondUpper:z2upper.show(),latentSecondDisplay:z2upper.f(),cLower:cLower.show(),Acoef:Acoef.show(),Bcoef:Bcoef.show(),BcoefDisplay:Bcoef.f(),epsilon:eps.show(),ratioUpper:boundRatio.show(),ratioDisplay:boundRatio.f()},mehlerImprovement:{rA:rA.show(),lambdaPrime:lambdaPrime.show(),EK2squaredUpper:MK2pow2.show(),EK2squaredDisplay:MK2pow2.f(),AoriginalUpper:AoriginalUpper.show(),Acoef:AcoefMehler.show(),AcoefDisplay:AcoefMehler.f(),epsilon:epsMehler.show(),ratioUpper:ratioMehler.show(),ratioDisplay:ratioMehler.f()},nearOriginalAddedNoise:{varianceMultiplier:td.show(),latentSignalUpper:Morig.sub(Norig).show(),noisyM2Upper:Mtd.show(),B_KL_lower:Btd.show(),B_KL_display:Btd.f(),A_upper:Aorig.show(),strictGap:Btd.sub(Aorig).show(),gapDisplay:Btd.sub(Aorig).f()},degreeSpecificAddedNoise:{varianceMultiplier:td2.show(),noiseParts:nParts.map(v=>v.show()),noisyM2Upper:Mtd2.show(),B_KL_lower:Btd2.show(),B_KL_display:Btd2.f(),strictGap:Btd2.sub(Aorig).show(),gapDisplay:Btd2.sub(Aorig).f()}};
console.log(JSON.stringify(result,null,2));