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
function boxcheck(box,beta,mar){let [L,t,m,G,Y]=box.map(x=>[...x]);let z=imc(ia(L,t),F(6)),m2=isq(m);if(cmp(z[0],Q("7.71"))>0n)return {done:true,why:'zcap'};z[1]=min(z[1],Q("7.71"));
if(cmp(m2[0],mul(F(8),sub(L[1],Q(".025"))))>0n)return {done:true,why:'J0'};
Y[1]=min(Y[1],sub(Q("59.38"),sq(z[0])));if(cmp(Y[0],Y[1])>0n)return {done:true,why:'D'};
let j=Z0,g=Z0,A0=Z0;
for(let iter=0;iter<3;iter++){let [j1,g1]=pair(L[1],Y[1],G[1]);j=max(j,j1);g=max(g,g1);if(cmp(j,sub(z[1],m2[0]))>0n||cmp(g,G[1])>0n)return {done:true,why:'spectral'};G[0]=max(G[0],g);Y[0]=max(Y[0],M(F(4),m2[0],j));let zm=min(max(mul(F(9),t[1]),z[0]),z[1]);A0=S(A(mul(F(18),n),M(F(18),t[1],zm)),sq(zm));let aMu=mul(m[1],cmp(m[1],Z0)>=0n?AHI:ALO);Y[1]=min(Y[1],div(sub(A0,mul(sub(F(162),aMu),g)),EPS));
if(cmp(Y[0],Y[1])>0n)return {done:true,why:'radial'};
let bm=sub(Y[1],M(F(4),m2[0],j)),dm=S(z[1],m2[0],j);if(cmp(bm,Z0)<0n||cmp(dm,Z0)<0n)return {done:true,why:'pair'};
let r=im(m, is(ia(z,I(mul(F(2),j))),imc(t,F(18)))),e=rootHi(mul(bm,dm));if(cmp(add(r[1],e),mul(ALO,G[0]))<0n||cmp(sub(r[0],e),mul(AHI,G[1]))>0n)return {done:true,why:'mean'};
let bb=cmp(m[1],Z0)>=0n?mul(aMu,G[1]):mul(aMu,g);
let gy= A(S(A0,mul(F(162),G[0])),bb,mul(F(18),mul(aHi,rootHi(mul(Y[1],max(Z0,sub(G[1],g)))))));
Y[1]=min(Y[1],gy);if(cmp(Y[0],Y[1])>0n)return {done:true,why:'radial2'}
}
let Qbox=ia(isq(z),Y),Lgrad=iv(sumI(imc(G,F(9)),imc(im(t,z),F(-1)),imc(Qbox,F(1,18)),[neg(n),neg(nlo)]),[aLo,aHi]);let alo=max(M(F(20,81),sq(G[0])),div(sq(abslo(Lgrad)),G[1])),rx=sumI(imc(G,F(9)),imc(im(t,z),F(-1)),imc(Qbox,F(-1,18)),[neg(n),neg(nlo)]);let Rcap=S(A(M(F(2,9),t[1],Qbox[1]),M(F(2,3),n,z[1])),M(F(5,9),TA,sq(G[0]))),r0=sumI(imc(im(t,m),F(-2)),imc(im([aLo,aHi],G),F(-1))),rmin=max(div(sq(abslo(rx)),z[1]),add(sq(abslo(r0)),div(sq(abslo(is(rx,im(m,r0)))),sub(z[1],m2[0])))),ahi=div(sub(Rcap,rmin),sub(F(6),mul(F(9),TA)));if(cmp(ahi,alo)<0n)return {done:true,why:'Rgram'};
let r2=sub(Rcap,mul(sub(F(6),mul(F(9),TA)),alo)),W=max(Z0,S(mul(F(9),ahi),mul(F(5,9),sq(G[0]))));if(cmp(r2,Z0)<0n)return {done:true,why:'R2'};

let [zl,zh]=z,[tl,th]=t,b2=sq(beta),Ghi=G[1],glo=G[0];
let jointCap=div(S(A(M(F(4),sq(th),zh),M(F(4),th,aHi,rootHi(mul(ahi,Ghi))),M(F(2,3),n,zh)),M(F(2,9),tl,sq(zl)),M(F(5,9),TA,sq(glo))),add(div(mul(sub(F(6),mul(F(9),TA)),b2),F(4)),mul(F(2,9),tl)));
let YH=min(Y[1],div(mul(F(4),ahi),b2),jointCap),kap=sub(mul(F(9),b2),th),emax=add(th,mar),d=sub(F(9),div(th,b2)),den=sub(d,M(F(6),TA,sub(ONE,b2)));
if(cmp(YH,Z0)<=0n)return {done:true,why:"YH"};
if(cmp(kap,Z0)>0n&&cmp(den,Z0)>0n&&cmp(zl,mul(F(6),emax))>0n){
let k2=div(mul(F(24),TA),den),gap=F(-100);
for(let i=10;i<=98;i+=2){let theta=F(i,100);if(cmp(mul(F(3),k2),mul(F(4),theta))>=0n)continue;
let AA=div(mul(sub(ONE,theta),kap),YH),BB=add(div(F(6),zh),M(div(k2,mul(F(4),theta)),div(mul(F(18),max(Z0,sub(zl,Ghi))),mul(zh,add(mul(F(3),zh),Ghi)))));
let low;
if(cmp(mul(AA,sq(zl)),mul(add(mul(F(36),AA),BB),sq(emax)))>=0n)low=add(div(mul(AA,sq(sub(zl,mul(F(6),emax)))),emax),mul(BB,emax));
else low=sub(M(two,zl,rootLo(mul(AA,add(mul(F(36),AA),BB)))),M(F(12),AA,zl));
gap=max(gap,sub(low,add(ONE,div(k2,mul(F(4),theta)))));
}
if(cmp(gap,Z0)>0n)return {done:true,why:"signed",gap};
}
return {done:false,box:[L,t,m,G,Y]};
}
function certify(beta,mar,maxbox=200000){let stack=[],stats={},nbox=0,maxdepth=0,mg=F(100);for(let si of [-1,1])stack.push({box:[I(Q(".098"),Q("1.285")),I(Z0,T),si===1?I(Z0,Q("2.78")):I(Q("-2.78"),Z0),I(Q(".344"),Q(".526")),I(Z0,Q("59.38"))],dep:0});
let scales=[Q(".02"),Q(".006"),Q(".08"),Q(".01"),Q(".4")];while(stack.length){let {box,dep}=stack.pop();maxdepth=Math.max(maxdepth,dep);if(++nbox>maxbox)return {ok:false,limit:true,nbox,maxdepth,stats};let res=boxcheck(box,beta,mar);if(res.done){stats[res.why]=(stats[res.why]||0)+1;if(res.gap)mg=min(mg,res.gap);continue}box=res.box;let k=0;for(let i=1;i<5;i++)if(cmp(div(sub(box[i][1],box[i][0]),scales[i]),div(sub(box[k][1],box[k][0]),scales[k]))>0n)k=i;if(dep>=80)return {ok:false,nbox,maxdepth,stats,box:box.map(a=>a.map(num))};let md=div(add(box[k][0],box[k][1]),two),bl=box.map(a=>[...a]),bh=box.map(a=>[...a]);bl[k][1]=md;bh[k][0]=md;stack.push({box:bh,dep:dep+1},{box:bl,dep:dep+1})}return {ok:true,nbox,maxdepth,stats,minGap:num(mg),minGapExact:str(mg),cache:cache.size}}
for(let [b,m] of [[".66",".002"],[".65",".002"]])console.log(JSON.stringify({beta:b,margin:m,...certify(Q(b),Q(m))}));