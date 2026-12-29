function runCertificate(log){
 const S=10n**15n;function F(a,b){if(b<=0n)throw Error("den");let q=a/b;return a<0n&&a%b!==0n?q-1n:q}const C=(a,b)=>-F(-a,b);
 function dec(x){let z=String(x),n=z[0]==="-";if(n)z=z.slice(1);let [a,b=""]=z.split(".");if(b.length>15)throw Error("precision");let y=BigInt(a)*S+BigInt((b+"0".repeat(15)).slice(0,15));return n?-y:y}
 const I=x=>{let y=dec(x);return[y,y]},int=x=>[x,x],min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[F(min(t),S),C(max(t),S)]};
 const div=(a,b)=>{if(b[0]<=0n)throw Error("division");let lo=a.flatMap(x=>b.map(y=>F(x*S,y))),hi=a.flatMap(x=>b.map(y=>C(x*S,y)));return[min(lo),max(hi)]};
 const sq=a=>[a[0]<=0n&&a[1]>=0n?0n:F(min(a.map(x=>x*x)),S),C(max(a.map(x=>x*x)),S)]; 
 function isqrt(x){if(x<0n)throw Error("sqrt");if(x<2n)return x;let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let z=(y+x/y)/2n;if(z>=y)return y;y=z}}
 const root=a=>{let x=isqrt(a[0]*S),y=isqrt(a[1]*S);return[x,y*y===a[1]*S?y:y+1n]};
 function atanpt(x){let u=int(x),x2=sq(u),p=u,t=I("0");for(let k=0;k<12;k++){let term=div(p,I(String(2*k+1)));t=add(t,k%2===0?term:neg(term));p=mul(p,x2)}let rem=div(p,I("25"));return[t[0],t[1]+rem[1]]}
 const atan=a=>[atanpt(a[0])[0],atanpt(a[1])[1]],pi=sub(mul(I("16"),atan(I(".2"))),mul(I("4"),atan(div(I("1"),I("239")))));
 const r=I(".1086"),lam=I("1.0367"),i=I(".27464"),j=I(".54885"),k=I(".17651"),u=I(".07456"),center=I(".92134"),L=I(".07473"),a=[dec("5.6118"),dec("5.6121")],d=I(".046916");
 if(add(add(i,j),k)[0]!==S)throw Error("weights");
 const a2=mul(I("324"),I(".0972"));if(sq(a)[0]>=a2[0]||sq(a)[1]<=a2[1])throw Error("a bracket");
 const cden=mul(I("4"),add(I("162"),mul(a,lam)));if(mul(d,cden)[0]<a2[1])throw Error("d too small");
 const p= root(div(r,I("9"))),v=mul(div(mul(I("4"),pi),I("9")),sub(I("1"),mul(p,sub(div(pi,I("2")),atan(p))))),g=div(sub(div(mul(I("4"),pi),I("3")),mul(r,v)),I("9")),sigma=root(v);
 const Bcap=mul(div(mul(I("8"),sq(pi)),sq(add(I("9"),r))),add(sub(div(I("4"),I("3")),I(".5")),div(I("1"),I("48"))));if(Bcap[1]>=dec(".814"))throw Error("B cap");
 const hv=div(mul(I("2"),sq(g)),I("3")),coeff=sub(a,div(mul(mul(I("8"),d),lam),j));if(coeff[0]<=0n)throw Error("coeff");
 const c0=add(mul(div(mul(I("4"),d),j),add(add(mul(g,sq(lam)),mul(u,sq(center))),div(hv,mul(I("4"),u)))),div(mul(sq(coeff),I(".814")),mul(cden,k))),
 c2=mul(div(mul(I("4"),d),j),sub(g,mul(mul(I("2"),u),center))),c4=add(div(d,mul(I("4"),i)),div(mul(mul(I("4"),d),u),j)),beta=sub(I("1"),c4);
 const num=x=>Number(x)/Number(S),fmt=a=>a.map(num);
 log({v:fmt(v),g:fmt(g),c0:fmt(c0),c2:fmt(c2),c4:fmt(c4),beta:fmt(beta),coeff:fmt(coeff)});
 function roots(aa,b,c,d){const p=c/aa-b*b/(3*aa*aa),q=2*b*b*b/(27*aa*aa*aa)-b*c/(3*aa*aa)+d/aa,s=p*p*p/27+q*q/4,shift=b/(3*aa);if(s>=0){let r=Math.sqrt(s);return[Math.cbrt(-q/2+r)+Math.cbrt(-q/2-r)-shift]}let r=2*Math.sqrt(-p/3),z=Math.acos(Math.max(-1,Math.min(1,(-q/2)/Math.sqrt(-p*p*p/27))))/3;return[r*Math.cos(z)-shift,r*Math.cos(z+2*Math.PI/3)-shift,r*Math.cos(z+4*Math.PI/3)-shift]}
 let nodes=0;
 function quartic(B,Cc,D){
  const aa=beta[0];if(aa<=0n)throw Error("beta");
  let A0=num(aa),b=num(B),c=num(Cc),d=num(D),rt=roots(4*A0,3*b,2*c,d).filter(x=>x>=0),guess=Math.min(0,...rt.map(w=>((A0*w+b)*w+c)*w*w+d*w));
  let target=BigInt(Math.floor((guess-.0000125)*Number(S)));
  let W=BigInt(Math.ceil(1+3*Math.abs(b)/A0+Math.sqrt(3*Math.abs(c)/A0)+Math.cbrt(3*Math.abs(d)/A0))),abs=x=>x<0n?-x:x;
  if(aa*W<3n*abs(B)||aa*W*W<3n*abs(Cc)||aa*W*W*W<3n*abs(D))throw Error("tail w");
  const w2=W*W,w3=w2*W,w4=w3*W;
  let bern=[0n,F(D*W,4n),F(D*W,2n)+F(Cc*w2,6n),F(3n*D*W,4n)+F(Cc*w2,2n)+F(B*w3,4n),aa*w4+B*w3+Cc*w2+D*W];
  const stack=[[bern,0]];while(stack.length){let [v,d]=stack.pop();nodes++;if(min(v)>=target)continue;if(d>=35)throw Error("failed rational Bernstein "+[num(B),num(Cc),num(D),num(target),num(min(v))]);let a=[v[0]],b=[v[4]];while(v.length>1){v=v.slice(1).map((z,n)=>F(z+v[n],2n));a.push(v[0]);b.push(v[v.length-1])}stack.push([a,d+1],[b.reverse(),d+1]);}
  return -target;
 }
 function expUpper(x){let b=div(I("1"),add(I("1"),div(int(x),I("4096"))))[1];for(let i=0;i<12;i++)b=C(b*b,S);return b;}
 const density=dec(".398943");if(mul(mul(int(density),int(density)),mul(I("2"),pi))[0]<S)throw Error("density cap");
 // For |z|>=8, |B|<=7|z|, |C|<=14 z², |D|<=12 |z|³, beta>.9.
 if(sigma[1]>=dec("2")||lam[1]>=dec("1.1")||beta[0]<dec(".9"))throw Error("tail assumption");
 // 20000 z^4 cap: using beta/3 terms, 3.91 B^4+0.84 C²+ ~1.3 D^(4/3), deliberately oversized.
 const tail=mul(I("40000"),mul(int(density),mul(int(expUpper(dec("32"))),I("536.375"))))[1];
 if(tail>=dec(".00001"))throw Error("tail too large");
 let rows=[];
 for(let ts of ["-.103","-.102","-.100","-.075"]){
  let tau=I(ts),cap=0n;const step=dec(".000125"),lim=dec("8");
  let C0=sub(mul(I("18"),tau),c2),D0=sub(L,mul(mul(I("18"),tau),lam)),D1=mul(I("18"),sub(tau,r));
  // Verify loose global tail coefficients using |z|>=8, |y|<=2|z|.
  const absI=a=>max(a.map(z=>z<0n?-z:z));
  if(dec("12")+C(mul(I("6"),lam)[1],8n)+C(absI(C0),64n)>dec("14"))throw Error("C tail");
  if(dec("8")+C(mul(I("12"),lam)[1],8n)+C(mul(I("2"),int(absI(D1)))[1],64n)+C(absI(D0),512n)>dec("12"))throw Error("D tail");
  for(let z=-lim;z<lim;z+=step){let zi=[z,z+step],y=mul(sigma,zi),y2=sq(y),y3=mul(y,y2);
   let B=sub(mul(I("3"),y),lam),Cq=add(sub(mul(I("3"),y2),mul(mul(I("3"),lam),y)),C0),D=add(add(sub(y3,mul(mul(I("3"),lam),y2)),mul(D1,y)),D0);
   let up=max([quartic(B[0],Cq[0],D[0]),quartic(-B[1],Cq[0],-D[1])]);
   let xx=div(sq(zi),I("2"))[0],p=C(C(step*density,S)*expUpper(xx),S);cap+=C(p*up,S);
  }
  cap+=tail;
  let numerator=sub(sub(mul(mul(a,lam),g),c0),int(cap))[0],den=add(L,mul(coeff,g))[1],lower=F(numerator*S,den);
  log({tau:ts,cap:num(cap),tail:num(tail),numerator:num(numerator),den:num(den),lower:num(lower),nodes});
  if(lower<=dec(".001"))throw Error("mean lower insufficient");
  rows.push({tau:ts,cap:num(cap),lower:num(lower)});
 }
 return rows;
}
runCertificate(x=>console.log(JSON.stringify(x)));
