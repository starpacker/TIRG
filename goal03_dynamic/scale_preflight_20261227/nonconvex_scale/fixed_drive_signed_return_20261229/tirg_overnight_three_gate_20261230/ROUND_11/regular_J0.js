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
const TA=Q(".0972"),ALO=Q("5.6118"),AHI=Q("5.613"),n=Q("4.189"),n2=Q("2.514"),EPS=Q(".98785");
const GRID=1024n,E=F(1,100000),shrink=sub(ONE,mul(two,E)),pi=Q("3.14159"),grid=[];
for(let i=1n;i<=GRID;i++){let h=mul(F(9),sq(add(F(i,GRID),mul(two,E)))),k=mul(F((i-1n)**2n,GRID*GRID),sq(shrink)),vol=M(F(4,3),pi,F(i**3n-(i-1n)**3n,GRID**3n),shrink,shrink,shrink);grid.push([h,k,vol])}
function cert(t,D){
const gu=div(add(n,div(sq(t),mul(F(4),sub(F(1,18),div(TA,F(16)))))),F(8)),cache=new Map();
const floorScaled=a=>a.n*scale/a.d,ceilScaled=a=>updiv(a.n*scale,a.d);
const cells=grid.map(([h,w,vol])=>{let hI=ceilScaled(h),wI=floorScaled(w),volI=floorScaled(vol),z=M(Q(".0144"),gu,h),uI=updiv(z.n*scale*scale,z.d);return [hI,wI,volI,uI]});
function pair(L,Y){let ll=F(updiv(500n*L.n,L.d),500),yy=F(updiv(8n*Y.n,Y.d),8),key=str(ll)+","+str(yy);if(cache.has(key))return cache.get(key);
let j=0n,g=0n,dj=0n,dg=0n;const lj=Q(".014"),lg=Q(".013"),ljI=14000000000n,lgI=13000000000n,B=A(mul(F(9),n2),mul(n,ll),Q(".00001")),L0=ceilScaled(ll),Y0=updiv(yy.n*scale*scale,36n*yy.d);
for(let [h,w,vol,u] of cells){let x=h+L0,C=updiv(x+sqrtInt(x*x+Y0+u)+1n,2n);let p=vol*scale/C,q=vol*w/C;j+=p;g+=q;
if(ljI*C*C<=scale*scale*scale){dj+=p+vol*ljI*C/(scale*scale)}else{dj+=vol*2n*sqrtInt(ljI*scale)/scale}if(lgI*C*C<=w*scale*scale){dg+=q+vol*lgI*C/(scale*scale)}else{dg+=vol*2n*sqrtInt(lgI*w)/scale}}
let out=[max(F(j,scale),sub(F(dj,scale),mul(lj,B))),max(F(g,scale),sub(F(dg,scale),mul(lg,B)))];cache.set(key,out);return out}
function gap(l,h,v,w,sg){v=max(v,sq(l));if(cmp(v,w)>0n)return F(100);h=min(h,rootHi(w));let p=w,x=sub(mul(F(6),add(D,t)),div(v,F(4)));if(cmp(x,Z0)<0n)return F(100);let z=min(mul(F(9),t),A(mul(F(6),add(D,t)),mul(F(3,4),p))),A0=S(A(mul(F(18),n),M(F(18),t,z)),sq(z)),L=add(D,div(p,F(8))),m=sg===1?mul(AHI,h):neg(mul(ALO,l));let j=Z0,g=Z0,Y=Z0;
for(let q=0;q<7;q++){Y=div(sub(A0,mul(sub(F(162),m),g)),EPS);if(cmp(Y,M(F(4),sq(l),j))<0n)return F(100);let [j1,g1]=pair(L,Y);if(cmp(j1,x)>0n)return F(100);if(cmp(j1,j)<=0n&&cmp(g1,g)<=0n)break;j=max(j,j1);g=max(g,g1)}
Y=div(sub(A0,mul(sub(F(162),m),g)),EPS);if(cmp(Y,M(F(4),sq(l),j))<0n)return F(100);let pp=min(mul(F(9),t),p),B0=S(A(sub(A0,mul(sub(F(162),mul(F(3),m)),g)),mul(Q(".0151"),Y),M(F(36),t,pp)),mul(F(2),sq(pp)),M(F(9),sq(l),j));if(cmp(B0,Z0)<0n)return F(100);let dmax=sub(x,j),u=div(sub(p,sq(l)),F(2));if(cmp(dmax,Z0)<0n||cmp(u,Z0)<0n)return F(100);let val;
if(sg===1){let k=add(mul(F(18),D),div(p,F(4))),dopt=dmax,extra;
if(cmp(l,Z0)>0n){let q=div(B0,mul(F(36),sq(l)));dopt=min(dmax,max(Z0,sub(q,u)));}
extra=sub(rootHi(mul(B0,add(dopt,u))),M(F(3),l,dopt));val=add(mul(k,h),extra);}
else{let k=S(mul(F(18),t),v,mul(F(3),j));val=add(max(mul(k,l),mul(k,h)),rootHi(mul(B0,add(dmax,u))))}
return sub(mul(ALO,g),val)}
let w=mul(F(24),add(t,D)),stack=[[-1,Z0,rootHi(w),0],[1,Z0,rootHi(w),0]],best=F(100),nbox=0;
while(stack.length){let [sg,l,h,depth]=stack.pop();if(++nbox>30000)return {ok:false,limit:true,nbox};let z=gap(l,h,sq(l),sq(h),sg);if(cmp(z,Z0)>0n){best=min(best,z);continue}if(depth>=26)return {ok:false,nbox,depth,gap:num(z),box:[sg,l,h].map(x=>typeof x==="number"?x:str(x))};let mid=div(add(l,h),two);stack.push([sg,l,mid,depth+1],[sg,mid,h,depth+1]);}return {ok:true,nbox,best:str(best),approx:num(best),cache:cache.size}
}
for(let d of [".001",".005",".010",".015",".020",".025",".030",".040",".050"]){console.log(JSON.stringify({t:".234",D:d,dual:true,...cert(Q(".234"),Q(d))}))}