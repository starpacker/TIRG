// Exact rational interval certificate with shared Fisher trace dual. No physical simulation.
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return {n:n/g,d:d/g}};
const Q=s=>{s=String(s);let [a,b=""]=s.split(".");return F(BigInt((a||"0")+b),10n**BigInt(b.length))};
const add=(a,b)=>F(a.n*b.d+b.n*a.d,a.d*b.d),neg=a=>F(-a.n,a.d),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a.n*b.n,a.d*b.d),div=(a,b)=>F(a.n*b.d,a.d*b.n),cmp=(a,b)=>a.n*b.d-b.n*a.d, sq=a=>mul(a,a);
const Z0=F(0), ONE=F(1),two=F(2),min=(...a)=>a.reduce((x,y)=>cmp(x,y)<=0?x:y),max=(...a)=>a.reduce((x,y)=>cmp(x,y)>=0?x:y);
const A=(a,...b)=>b.reduce(add,a), M=(a,...b)=>b.reduce(mul,a), S=(a,...b)=>b.reduce(sub,a);
const ceil=a=>-((-a.n)/a.d)+(a.n>0n&&a.n%a.d!==0n?1n:0n); // for positive only used below
const updiv=(n,d)=>(n+d-1n)/d;
const sqrtInt=x=>{if(x<2n)return x;let y=1n<<BigInt((x.toString(2).length+1)>>1);while(true){let z=(y+x/y)>>1n;if(z>=y)return y;y=z}};
const scale=10n**12n,rootLo=a=>F(sqrtInt(a.n*scale*scale/a.d),scale),rootHi=a=>add(rootLo(a),F(1,scale));
const num=a=>Number(a.n)/Number(a.d),str=a=>a.n.toString()+"/"+a.d.toString();
const t=Q(".234"),gu=Q(".526"),glo=Q(".353"),TA=Q(".0972"),ALO=Q("5.6118"),AHI=Q("5.613"),n=Q("4.189"),n2=Q("2.514");
const ks=[8,12,16,24,32,48,64,96,128,162].map(x=>F(x));
const GRID=1024n,E=F(1,100000),shrink=sub(ONE,mul(two,E)),pi=Q("3.14159"),grid=[];
for(let i=1n;i<=GRID;i++){let h=mul(F(9),sq(add(F(i,GRID),mul(two,E)))),k=mul(F((i-1n)**2n,GRID*GRID),sq(shrink)),vol=M(F(4,3),pi,F(i**3n-(i-1n)**3n,GRID**3n),shrink,shrink,shrink);grid.push([h,k,vol])}
const caps=ks.map(k=>[k,div(mul(F(81),TA),mul(F(4),k))]);
function cert(D){
const cache=new Map(),B=A(mul(F(9),n2),mul(n,D),Q(".00001"));
function pair(Y){let yy=F(updiv(8n*Y.n,Y.d),8);let key=str(yy);if(cache.has(key))return cache.get(key);
let j=0n,g=0n,dj=0n,dg=0n;const lj=Q(".014"),lg=Q(".013");
for(let [h,w,vol] of grid){
 let x=add(h,D),c=div(add(x,rootHi(A(sq(x),div(yy,F(36)),M(Q(".0144"),gu,h)))),two);
 let p=mul(vol,div(ONE,c)),q=mul(p,w);j+=p.n*scale/p.d;g+=q.n*scale/q.d;
 let a=cmp(M(lj,c,c),ONE)<=0n?A(div(ONE,c),mul(lj,c)):mul(two,rootLo(lj));
 let b=cmp(M(lg,c,c),w)<=0n?A(div(w,c),mul(lg,c)):mul(two,rootLo(mul(lg,w)));
 let p1=mul(vol,a),q1=mul(vol,b);dj+=p1.n*scale/p1.d;dg+=q1.n*scale/q1.d;
}
let out=[max(F(j,scale),sub(F(dj,scale),mul(lj,B))),max(F(g,scale),sub(F(dg,scale),mul(lg,B)))];cache.set(key,out);return out}
function upperY(A0,j,g,lo,w){let vals=[];for(let [k,c] of caps){if(cmp(k,w)<0n)continue;vals.push(div(S(A0,mul(sub(F(162),k),max(g,glo)),mul(sub(k,w),g),M(F(4),c,sq(lo),j)),sub(ONE,c)))}return min(...vals)}
function check(zlo,zhi,lo,hi,sg){
 let xd=sub(zhi,sq(lo));if(cmp(xd,Z0)<=0n)return F(100);
 let w=sg===1?mul(AHI,hi):neg(mul(ALO,lo));let j=Z0,g=Z0;
 for(let i=0;i<7;i++){if(cmp(j,xd)>0n)return F(100);let u=min(max(mul(F(9),t),A(j,sq(lo)),zlo),zhi),Y=upperY(S(A(mul(F(18),n),M(F(18),t,u)),sq(u)),j,g,lo,w);if(cmp(Y,Z0)<0n||cmp(sub(Y,M(F(4),sq(lo),j)),Z0)<0n)return F(100);let [j1,g1]=pair(Y);j=max(j,j1);g=max(g,g1)}
 if(cmp(j,xd)>0n)return F(100);let u=min(max(mul(F(9),t),A(j,sq(lo)),zlo),zhi),A0=S(A(mul(F(18),n),M(F(18),t,u)),sq(u)),Y=upperY(A0,j,g,lo,w),d=sub(xd,j),b=sub(Y,M(F(4),sq(lo),j));if(cmp(d,Z0)<0n||cmp(b,Z0)<0n)return F(100);
 let val=sg===1?mul(hi,max(Z0,sub(mul(F(18),D),mul(two,sq(lo))))):mul(hi,max(Z0,S(mul(F(18),t),sq(lo),mul(F(3),j)))),k0=sg===1?mul(two,lo):lo;
 let x=cmp(k0,Z0)>0n?min(d,div(b,M(F(4),sq(k0)))):d,rhs=S(A(val,rootHi(mul(x,b))),mul(k0,x)),g0=max(g,glo),gap=sub(mul(ALO,g0),rhs);
 for(let nK=1;nK<=80;nK++){let k=F(nK,100),ck=sub(div(AHI,F(4)),mul(sub(F(162),div(mul(F(81),TA),F(4))),k));if(cmp(ck,Z0)>0n)continue;let cg=sub(neg(mul(k,sub(F(162),w))),ck),cG=sub(ck,ALO);if(cmp(cg,Z0)>0n){cG=add(cG,cg);cg=Z0}if(cmp(cG,Z0)>=0n)throw Error("sign");
 let rhs=A(val,mul(k,S(A0,M(F(4),sq(lo),j))),mul(max(Z0,sub(div(ONE,mul(F(4),k)),k0)),d),mul(cg,g),mul(cG,g0));gap=max(gap,neg(rhs))}
 return gap
}
let Z=mul(F(6),add(D,t)),stack=[[-1,Z0,Z,Z0,rootHi(Z),0],[1,Z0,Z,Z0,rootHi(Z),0]],worst=F(100),total=0;
while(stack.length){let [sg,zl,zh,lo,hi,dep]=stack.pop();if(++total>40000)return {ok:false,total,gap:str(worst)};if(cmp(sq(lo),zh)>0n)continue;hi=min(hi,rootHi(zh));let gap=check(zl,zh,lo,hi,sg);if(cmp(gap,Z0)>0n){worst=min(worst,gap);continue}if(dep>=24)return {ok:false,total,gap:str(gap),approx:num(gap),which:[sg,...[zl,zh,lo,hi].map(str)]};if(cmp(sub(zh,zl),mul(two,sub(hi,lo)))>0n){let md=div(add(zl,zh),two);stack.push([sg,zl,md,lo,hi,dep+1],[sg,md,zh,lo,hi,dep+1])}else{let md=div(add(lo,hi),two);stack.push([sg,zl,zh,lo,md,dep+1],[sg,zl,zh,md,hi,dep+1])}}
return {ok:true,total,gap:str(worst),approx:num(worst),cache:cache.size}
}
function floorCert(){
const ell=Q(".098"),end=Q(".16"),step=Q(".001");let best=F(100),arg=null,rows=0;const cache=new Map();
function pairB(l,Y){let key=str(l)+","+str(Y);if(cache.has(key))return cache.get(key);let j=0n,g=0n,dj=0n,dg=0n;const lj=Q(".014"),lg=Q(".013"),B=A(mul(F(9),n2),mul(n,l),Q(".00001"));for(let [h,w,vol] of grid){let x=add(h,l),c=div(add(x,rootHi(A(sq(x),div(Y,F(36)),M(Q(".0144"),gu,h)))),two);let p=mul(vol,div(ONE,c)),q=mul(p,w);j+=p.n*scale/p.d;g+=q.n*scale/q.d;let a=cmp(M(lj,c,c),ONE)<=0n?A(div(ONE,c),mul(lj,c)):mul(two,rootLo(lj));let b=cmp(M(lg,c,c),w)<=0n?A(div(w,c),mul(lg,c)):mul(two,rootLo(mul(lg,w)));let p1=mul(vol,a),q1=mul(vol,b);dj+=p1.n*scale/p1.d;dg+=q1.n*scale/q1.d;}let out=[max(F(j,scale),sub(F(dj,scale),mul(lj,B))),max(F(g,scale),sub(F(dg,scale),mul(lg,B)))];cache.set(key,out);return out}
function ybound(A0,b,m){let w=mul(AHI,m),vals=[];for(let [k,c] of caps){if(cmp(k,w)<0n)continue;vals.push(div(S(A0,mul(sub(F(162),k),max(b,glo)),mul(sub(k,w),b)),sub(ONE,c)))}return min(...vals)}
let l=ell;
while(cmp(l,end)<0n){let h=min(end,add(l,step)),zl=mul(F(6),l),zh=mul(F(6),add(h,t)),j=Z0,b=Z0;
 for(let i=0;i<7;i++){if(cmp(j,zh)>0n)break;let m=rootHi(sub(zh,j)),z=min(max(mul(F(9),t),zl,j),zh),Y=ybound(S(A(mul(F(18),n),M(F(18),t,z)),sq(z)),b,m);if(cmp(Y,Z0)<0n)break;Y=F(updiv(8n*Y.n,Y.d),8);let [j1,b1]=pairB(h,Y);j=max(j,j1);b=max(b,b1)}
 if(cmp(j,zh)<=0n){let m=rootHi(sub(zh,j)),z=min(max(mul(F(9),t),zl,j),zh),Y=ybound(S(A(mul(F(18),n),M(F(18),t,z)),sq(z)),b,m);if(cmp(Y,Z0)>=0n){let f=div(mul(two,sq(l)),add(l,rootHi(add(sq(l),div(Y,F(36))))));if(cmp(f,best)<0n){best=f;arg=[l,h,Y,j,b].map(str)}}}
 l=h;rows++;
}
// for lambda>=.16, Y<=Qcap=8.125², monotonic.
let tail=div(mul(two,sq(end)),add(end,rootHi(add(sq(end),div(sq(Q("8.125")),F(36))))));if(cmp(tail,best)<0n){best=tail;arg=["tail"]}return {best:str(best),approx:num(best),rows,arg,tail:num(tail)}
}

console.log(JSON.stringify({force_floor:floorCert()}));
