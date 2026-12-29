function check(){const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a||1n};class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)}mul(x){return new Q(this.a*x.a,this.b*x.b)}div(x){return new Q(this.a*x.b,this.b*x.a)}pow(k){return new Q(this.a**BigInt(k),this.b**BigInt(k))}lt(x){return this.a*x.b<x.a*this.b}num(){return Number(this.a)/Number(this.b)}}const q=x=>{let s=String(x),n=s[0]==="-";if(n)s=s.slice(1);let [a,b=""]=s.split(".");return new Q((n?-1n:1n)*BigInt((a||"0")+b),10n**BigInt(b.length))};function assert(x,msg){if(!x)throw Error(msg)}
let v=q(0);for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)for(let k=-3;k<=3;k++){let s=i*i+j*j+k*k;if(s<=9)v=v.add(q(1).div(q(3).mul(q(9*s).add(q("2.974")))))}
const sigma=q(".425192"),cv=q(1).div(q("47.974"));assert(cv.lt(q(".020845")),"cv");
const M=q(".020845").pow(2).mul(q(3).add(sigma.mul(q("9.798"))));assert(q(96).lt(q("9.798").pow(2))&&M.lt(q(".00312")),"M4");
assert(q(".0508").pow(2).mul(q(".00312")).lt(q(".02005082").pow(3)),"L1");
assert(q("1.4142").pow(2).lt(q(2)),"sqrt2");const source=q(".18").mul(q("1.4142")).mul(q(".0508"));assert(q(".01293").lt(source),"source");
assert(v.lt(q("1.1")),"point variance");assert(q(".824").pow(2).lt(q(3).mul(q(".476").pow(2))),"mean");
const m=q(".476"),vmax=q("1.1"),m4=m.pow(4).add(q(6).mul(m.pow(2)).mul(vmax)).add(q(3).mul(vmax.pow(2))),m8=m.pow(8).add(q(28).mul(m.pow(6)).mul(vmax)).add(q(210).mul(m.pow(4)).mul(vmax.pow(2))).add(q(420).mul(m.pow(2)).mul(vmax.pow(3))).add(q(105).mul(vmax.pow(4)));
assert(m8.lt(q("17.142").pow(2)),"m8");const Y=m4.add(sigma.mul(q("17.142")));assert(Y.lt(q("12.47")),"Y");
const L=q(".358"),a2=q(".0972"),g=q(".492"),upper=(h,c)=>{let x=q(h).add(L),rad=x.pow(2).add(q("12.47").div(q(36))).add(q(4).mul(a2).mul(q(h)).mul(g).div(q(9)));assert(rad.lt(q(c).mul(q(2)).sub(x).pow(2)),"Fisher")};upper(1,"1.423");upper(2,"2.4");assert(q(9).mul(q("1.423").add(q("2.4"))).lt(q(36)),"T");
assert(q(".00000116").mul(q(36)).lt(q(".01293").sub(q(".00646")).pow(2)),"dichotomy");
return {pointGammaVariance:v.num(),gammaCameraVariance:cv.num(),actualCameraFourthUpper:M.num(),actualCameraL1Lower:.0508,directCurlLower:source.num(),actualYUpper:Y.num(),scoreTestNormUpper:6,hiddenDefectThreshold:.00646,projectedVelocitySquareThreshold:1.16e-6}}
console.log(JSON.stringify(check(),null,2));
