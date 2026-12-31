// Independent directed fixed-point interval replay of original R3 terminal detection bounds.
// Math only: no stochastic trajectory or original certificate reconstruction.
const S=10n**45n;
const floor=(a,b)=>{if(b<0n){a=-a;b=-b}const q=a/b,r=a%b;return r<0n?q-1n:q};
const ceil=(a,b)=>-floor(-a,b);
const I=(s)=>{s=String(s);let neg=s.startsWith("-");if(neg)s=s.slice(1);let [w,f=""]=s.split(".");let n=BigInt(w||"0")*S+BigInt((f+"0".repeat(45)).slice(0,45)||"0");return neg?{l:-n,h:-n}:{l:n,h:n}};
const add=(a,b)=>({l:a.l+b.l,h:a.h+b.h}), neg=a=>({l:-a.h,h:-a.l}), sub=(a,b)=>add(a,neg(b));
const minz=a=>a.reduce((x,y)=>x<y?x:y),maxz=a=>a.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{let p=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return{l:floor(minz(p),S),h:ceil(maxz(p),S)}};
const div=(a,b)=>{if(b.l<=0n&&b.h>=0n)throw Error("divide by zero interval");let p=[[a.l,b.l],[a.l,b.h],[a.h,b.l],[a.h,b.h]];return{l:minz(p.map(([x,y])=>floor(x*S,y))),h:maxz(p.map(([x,y])=>ceil(x*S,y)))}};
const pow=(a,n)=>{let b=I(1);for(let j=0;j<n;j++)b=mul(a,b);return b};
const sqrtn=n=>{if(n<0n)throw Error("negative sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(1){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
const sqrt=a=>({l:sqrtn(a.l*S),h:sqrtn(a.h*S)+(sqrtn(a.h*S)**2n===a.h*S?0n:1n)});
const abs=a=>a.l>=0n?a:a.h<=0n?neg(a):({l:0n,h:maxz([-a.l,a.h])});
const maxI=(a,b)=>({l:maxz([a.l,b.l]),h:maxz([a.h,b.h])});
const minI=(a,b)=>({l:minz([a.l,b.l]),h:minz([a.h,b.h])});
const scalar=n=>I(n);
function atanInv(q){let x=div(I(1),I(q)),x2=pow(x,2),t=x,sum=I(0);for(let i=0;i<150;i++){let term=div(t,I(2*i+1));sum=i%2?sub(sum,term):add(sum,term);t=mul(t,x2)}const next=div(t,I(301));return {l:sum.l,h:add(sum,next).h}}
const pi=sub(mul(I(16),atanInv(5)),mul(I(4),atanInv(239)));
function expPosPoint(v){let x={l:v,h:v},sum=I(1),t=I(1);for(let n=1;n<=240;n++){t=div(mul(t,x),I(n));sum=add(sum,t)}let next=div(mul(t,x),I(241)),r=div(x,I(242));if(r.h>=S)throw Error("exp tail");return{l:sum.l,h:add(sum,div(next,sub(I(1),r))).h}}
function expPoint(v){return v>=0n?expPosPoint(v):div(I(1),expPosPoint(-v))}
function exp(x){return{l:expPoint(x.l).l,h:expPoint(x.h).h}}
function phiNegPoint(v){const x={l:v,h:v};let base=x,t=x,sum=I(0),x2=pow(x,2);for(let k=0;k<80;k++){const term=div(t,I(2*k+1));sum=k%2?sub(sum,term):add(sum,term);t=div(mul(t,x2),I(2*(k+1)))}const next=div(t,I(161));const integ={l:sum.l,h:add(sum,next).h};return sub(I(.5),div(integ,sqrt(mul(I(2),pi))))}
const phiNeg=x=>({l:phiNegPoint(x.h).l,h:phiNegPoint(x.l).h});
const normalDensity=x=>div(exp(neg(div(pow(x,2),I(2)))),sqrt(mul(I(2),pi)));
function J(j,c){if(j===0)return div(sqrt(div(pi,c)),I(2));if(j===1)return div(I(1),mul(I(2),c));return div(mul(I(j-1),J(j-2,c)),mul(I(2),c))}
const A_n=I(28230),A_v=div(I("0.000050166842"),I(4)),lam=mul(A_n,A_v);
const Aerr=sub(phiNeg(sqrt(mul(I(2),lam))),div(mul(mul(mul(A_n,pow(A_v,2)),exp(neg(lam))),add(J(0,lam),J(2,lam))),pi));
const n=I(28200),T=I(58),K=I(222),z=I(".00007321"),B=I("5.33"),A=div(B,mul(I(6),sqrt(n))),D=div(K,mul(I(24),n));
const vmin=div(pow(I(".84575"),2),mul(n,z));
const third=sqrt(sqrt(mul(z,pow(K,3))));
function bound(vlo,vhi){
const v0=I(vlo),v1=I(vhi),c=sub(div(v0,I(2)),I(".03"));
const x=div(I(".84575"),sqrt(v1)),y=div(I(".9"),sqrt(v0));
const main=add(phiNeg(x),div(mul(I(".1211"),pow(pi,2)),mul(v0,pow(T,2))));
const cubic=mul(div(A,mul(v0,sqrt(v0))),add(mul(normalDensity(x),maxI(abs(sub(I(1),pow(x,2))),abs(sub(I(1),pow(y,2))))),div(mul(I(3),pow(pi,2)),mul(mul(mul(I(2),v0),pow(T,2)),sqrt(mul(I(2),pi))))));
const low=add(add(div(mul(I(2),D),mul(pi,pow(v0,2))),div(add(add(mul(pow(A,2),J(5,c)),mul(mul(mul(I(2),A),D),J(6,c))),mul(pow(D,2),J(7,c))),mul(I(2),pi))),div(add(add(mul(I(".81"),J(1,c)),mul(I(".9"),J(2,c))),div(J(3,c),I(4))),mul(mul(I(2),n),pi)));
const F1=mul(I(".96"),minI(sub(mul(I(32),v0),mul(D,I(4096))),mul(pow(v0,2),sub(I("312.5"),mul(D,I(390625))))));
const high=add(div(add(add(mul(I(2),exp(neg(F1))),exp(neg(mul(I(15),pow(v0,2))))),mul(mul(I(2),exp(neg(mul(I(32),v0)))),add(I(1),mul(I(512),A)))),pi),div(mul(pi,pow(sub(I(1),sqrt(v0)),4)),mul(I(12),sqrt(v0))));
return add(add(main,cubic),add(low,high));
}
const segments=[[".345",".42"],[".42",".49"],[".49",".70"],[".70",".90"],[".90",".98"],[".98",".995"],[".995","1"]];
const rows=segments.map(([lo,hi])=>({lo,hi,b:bound(lo,hi)}));
const tv=d=>sqrt(div(mul(I(28229),div(I(123),I(".9352"))),mul(I(2),sub(exp(mul(I(2),I(d))),I(1)))));
const show=a=>({lo:Number(a.l)/Number(S),hi:Number(a.h)/Number(S)});
const out={pi:show(pi),A_lower:show(Aerr),vmin:show(vmin),third:show(third),rows:rows.map(x=>({lo:x.lo,hi:x.hi,Bbound:show(x.b)})),TV20:show(tv("20")),TV18_04:show(tv("18.04"))};
const assert=(x,m)=>{if(!x)throw Error(m)};
assert(Aerr.l>I(".20002").h,"A lower");
assert(vmin.l>I(".345").h,"v range");
assert(third.h<I("5.33").l,"third cap");
assert(rows.every(r=>r.b.h<I(".19995").l),"B upper");
assert(tv("20").h<I(".000003").l,"TV d20");
assert(tv("18.04").h<I(".000019938").l,"TV d18.04");
function decimal(n){const s=n.toString().padStart(46,"0");return s.slice(0,-45)+"."+s.slice(-45);}
const exact={A_lower:decimal(Aerr.l),B_upper:decimal(maxz(rows.map(r=>r.b.h))),TV20:decimal(tv("20").h),TV18_04:decimal(tv("18.04").h),rows:rows.map(r=>({lo:r.lo,hi:r.hi,upper:decimal(r.b.h)})),assertions:"all passed"};
console.log(JSON.stringify(exact,null,2));