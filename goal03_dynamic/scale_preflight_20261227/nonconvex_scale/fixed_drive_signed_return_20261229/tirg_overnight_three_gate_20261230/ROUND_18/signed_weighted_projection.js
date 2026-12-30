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

const TA=Q(".0972"),ALO=Q("5.6118"),AHI=Q("5.613"),aLo=div(ALO,F(18)),aHi=div(AHI,F(18)),n=Q("4.189"),nlo=Q("4.188"),n2=Q("2.514"),EPS=Q(".98785"),T=Q(".234");
const GRID=1024n,E=F(1,100000),shrink=sub(ONE,mul(two,E)),pi=Q("3.14159"),grid=[];
const fl=a=>a.n*scale/a.d,ce=a=>updiv(a.n*scale,a.d);
for(let i=1n;i<=GRID;i++){let h=mul(F(9),sq(add(F(i,GRID),mul(two,E)))),k=mul(F((i-1n)**2n,GRID*GRID),sq(shrink)),vol=M(F(4,3),pi,F(i**3n-(i-1n)**3n,GRID**3n),shrink,shrink,shrink);grid.push([ce(h),fl(k),fl(vol)])}
const cache=new Map();
function pair(L,Y,G){let ll=F(updiv(8000n*L.n,L.d),8000),yy=F(updiv(64n*Y.n,Y.d),64),gg=F(updiv(2000n*G.n,G.d),2000),key=[ll,yy,gg].map(str).join(",");if(cache.has(key))return cache.get(key);const L0=ce(ll),Y0=updiv(yy.n*scale*scale,36n*yy.d),gi=ce(gg),ljI=14000000000n,lgI=13000000000n,B=A(mul(F(9),n2),mul(n,ll),Q(".00001"));let j=0n,g=0n,dj=0n,dg=0n,cc=[1n,2n,4n,8n],joint=cc.map(()=>0n);
for(let [h,w,vol] of grid){let x=h+L0,u=updiv(144n*gi*h,10000n),C=updiv(x+sqrtInt(x*x+Y0+u)+1n,2n),p=vol*scale/C,q=vol*w/C;j+=p;g+=q;if(ljI*C*C<=scale**3n)dj+=p+vol*ljI*C/(scale*scale);else dj+=vol*2n*sqrtInt(ljI*scale)/scale;if(lgI*C*C<=w*scale*scale)dg+=q+vol*lgI*C/(scale*scale);else dg+=vol*2n*sqrtInt(lgI*w)/scale;for(let i=0;i<cc.length;i++){let ww=scale+cc[i]*w,ll=ljI+cc[i]*lgI;if(ll*C*C<=ww*scale*scale)joint[i]+=vol*ww/C+vol*ll*C/(scale*scale);else joint[i]+=vol*2n*sqrtInt(ll*ww)/scale}}
let out=[max(F(j,scale),sub(F(dj,scale),mul(Q(".014"),B))),max(F(g,scale),sub(F(dg,scale),mul(Q(".013"),B)))];for(let i=0;i<cc.length;i++){let l=F(ljI+cc[i]*lgI,scale);out[0]=max(out[0],S(F(joint[i],scale),mul(l,B),mul(F(cc[i]),gg)))}cache.set(key,out);return out}
const I=(l,h=l)=>[l,h],ia=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],is=(x,y)=>[sub(x[0],y[1]),sub(x[1],y[0])],im=(x,y)=>{let a=x.flatMap(v=>y.map(w=>mul(v,w)));return [min(...a),max(...a)]},imc=(x,c)=>im(x,I(c)),iny=x=>cmp(x[0],Z0)>=0?x:cmp(x[1],Z0)<=0?[neg(x[1]),neg(x[0])]:[Z0,max(neg(x[0]),x[1])],isq=x=>{let y=iny(x);return [sq(y[0]),sq(y[1])]},iv=(x,y)=>{if(cmp(y[0],Z0)<=0n)throw Error("zero interval");return im(x,[div(ONE,y[1]),div(ONE,y[0])])},sumI=(...x)=>x.reduce(ia),subI=(x,...y)=>y.reduce(is,x),abslo=x=>iny(x)[0];

function box(z,t,beta,mar){
 let [zl,zh]=z,[tl,th]=t;zl=max(zl,mul(F(6),add(Q(".098"),tl)));if(cmp(zl,zh)>0n)return {excluded:true};
 let lhi=sub(div(zh,F(6)),tl),Y=sub(Q("59.38"),sq(zl)),j=Z0,g=Q(".344"),m=Z0;
 if(cmp(Y,Z0)<0n)return {excluded:true};
 let zm=min(max(mul(F(9),th),zl),zh),A0=S(A(mul(F(18),n),M(F(18),th,zm)),sq(zm));
 for(let k=0;k<6;k++){
 let [j0,g0]=pair(lhi,Y,Q(".526"));j=max(j,j0);g=max(g,g0);if(cmp(j,zh)>0n||cmp(g,Q(".526"))>0n)return {excluded:true};
 m=min(rootHi(max(Z0,sub(zh,j))),rootHi(max(Z0,mul(F(8),sub(lhi,Q(".025"))))));
 // true radial score envelope. Guard the actual coefficient strictly positive.
 let cc=sub(F(162),mul(AHI,m));if(cmp(cc,Z0)<=0n)throw Error("radial");
 Y=min(Y,div(sub(A0,mul(cc,g)),EPS));if(cmp(Y,Z0)<0n)return {excluded:true};
 }
 let Qhi=min(Q("59.38"),add(sq(zh),Y));
 let Acap=div(S(A(M(F(2,9),th,Qhi),M(F(2,3),n,zh)),M(F(5,9),TA,sq(g))),sub(F(6),mul(F(9),TA)));
// complete exact square after R vs X Gram: Rcap−rX²/z
let signedQuad=div(S(A(M(F(36),th,Q(".526")),M(F(2,3),n,zh)),M(F(4),tl,nlo),M(F(5,9),TA,sq(g))),sub(F(6),mul(F(9),TA)));
Acap=min(Acap,signedQuad);
 if(cmp(Acap,Z0)<0n)return {excluded:true};
 let b2=sq(beta),jointCap=div(S(A(M(F(4),sq(th),zh),M(F(4),th,aHi,rootHi(mul(Acap,Q(".526")))),M(F(2,3),n,zh)),M(F(2,9),tl,sq(zl)),M(F(5,9),TA,sq(g))),add(div(mul(sub(F(6),mul(F(9),TA)),b2),F(4)),mul(F(2,9),tl))),YH=min(Y,div(mul(F(4),Acap),b2),jointCap),kap=sub(mul(F(9),b2),th),emax=add(th,mar),d=sub(F(9),div(th,b2)),den=sub(d,M(F(6),TA,sub(ONE,b2)));
 if(cmp(kap,Z0)<=0n||cmp(den,Z0)<=0n||cmp(zl,mul(F(6),emax))<=0n)return {gap:F(-100),YH,Acap,j,g};
 let k2=div(mul(F(24),TA),den),gap=F(-100);
 if(cmp(YH,Z0)<=0n)return {excluded:true};
 for(let i=10;i<=38;i++){let theta=F(i,40);if(cmp(mul(F(3),k2),mul(F(4),theta))>=0n)continue;
 let AA=div(mul(sub(ONE,theta),kap),YH),BB=add(div(F(6),zh),M(div(k2,mul(F(4),theta)),div(mul(F(18),max(Z0,sub(zl,Q(".526")))),mul(zh,add(mul(F(3),zh),Q(".526"))))));
 let low;
 if(cmp(mul(AA,sq(zl)),mul(add(mul(F(36),AA),BB),sq(emax)))>=0n)low=add(div(mul(AA,sq(sub(zl,mul(F(6),emax)))),emax),mul(BB,emax));
 else low=sub(M(two,zl,rootLo(mul(AA,add(mul(F(36),AA),BB)))),M(F(12),AA,zl));
 gap=max(gap,sub(low,add(ONE,div(k2,mul(F(4),theta)))));
 }
 return {gap,YH,Acap,j,g};
}
function certify(beta,mar){
 let stack=[{z:[Q(".588"),Q("7.71")],t:[Z0,Q(".234")],dep:0}],count=0,ok=0,ex=0,depth=0,mg=F(100);
 while(stack.length){let {z,t,dep}=stack.pop();count++;depth=Math.max(depth,dep);let res=box(z,t,beta,mar);if(res.excluded){ex++;continue}
 if(cmp(res.gap,Z0)>0n){ok++;mg=min(mg,res.gap);continue}
 if(dep>=38)return {beta:num(beta),margin:num(mar),ok:false,count,depth,box:{z:z.map(num),t:t.map(num),gap:num(res.gap),YH:num(res.YH),Acap:num(res.Acap)}};
 let zz=div(sub(z[1],z[0]),Q(".02")),tt=div(sub(t[1],t[0]),Q(".003")),sel=cmp(zz,tt)>=0n?"z":"t",r=sel==="z"?z:t,mid=div(add(r[0],r[1]),two);
 stack.push({z:sel==="z"?[mid,r[1]]:z,t:sel==="t"?[mid,r[1]]:t,dep:dep+1},{z:sel==="z"?[r[0],mid]:z,t:sel==="t"?[r[0],mid]:t,dep:dep+1});
 }
 return {beta:num(beta),margin:num(mar),ok:true,count,okboxes:ok,excluded:ex,depth,minGap:num(mg),minGapExact:str(mg),cache:cache.size};
}
for(let [b,m] of [[".73",".002"],[".72",".002"],[".7",".002"],[".68",".002"],[".65",".002"],[".75",".02"],[".8",".03"],[".8",".04"]])console.log(JSON.stringify(certify(Q(b),Q(m))));
