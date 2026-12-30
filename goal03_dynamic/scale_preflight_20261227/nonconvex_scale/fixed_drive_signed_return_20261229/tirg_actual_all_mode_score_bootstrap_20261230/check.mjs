function check(){
const S=10n**15n,N=65536n,pi4L=12566368n;const f=(n,d=1)=>[BigInt(n),BigInt(d)],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],div=(a,b)=>[a[0]*b[1],a[1]*b[0]],sq=a=>mul(a,a),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],ok=(z,msg)=>{if(!z)throw Error(msg)};
const t=f(234,1000),a2=f(972,10000),cu=f(156,1000),n=f(4189,1000),c=sub(f(1,18),div(a2,f(16)));
ok(lt(div(a2,f(4)),sq(cu)),"active half bound");
ok(lt(f(526,1000),sq(f(726,1000)))&&lt(sq(f(725,1000)),f(526,1000)),"root bounds");
ok(lt(add(n,mul(f(9,2),sq(add(t,mul(cu,f(726,1000)))))),mul(f(9),f(526,1000))),"optimized radial G cap");
ok(lt(mul(mul(f(9,2),cu),add(div(t,f(725,1000)),cu)),f(9)),"cap polynomial monotone");
ok(lt(div(mul(a2,f(526,1000)),f(27)),f(21,10000)),"high-mode score fee");
ok(lt(add(div(sq(t),mul(f(4),div(f(8),f(6)))),f(21,10000)),f(13,1000)),"all-mode score fee");
function integrals(x,lowFee=130){
 let ah=0n,al=0n,gh=0n,gl=0n;
 for(let i=0n;i<N;i++){let fee=i>=N/4n?21n:BigInt(lowFee);let den=270000n*i*i+(BigInt(x)*5n+fee*3n)*N*N;
  let A=S*30000n*i*i/den,G=S*30000n*i**4n/(N*N*den);
  if(i>=N/2n){ah+=A;gh+=G}else{al+=A;gl+=G}
 }
 const cv=v=>v*pi4L/(1000000n*N);
 return {A:cv(ah+al),G:cv(gh+gl),AH:cv(ah),GH:cv(gh)}
}
let rows=[];
for(let [x,g,next] of [[9510,34040,8299],[8299,35135,8148],[8148,35280,8128],[8128,35300,8125]]){
 let I=integrals(x);ok(I.G>BigInt(g)*S/100000n,"integral strict lower "+x);
 let z=f(next,1000),res=sub(add(mul(c,sq(z)),mul(f(8),f(g,100000))),add(mul(t,z),n));ok(lt(f(0),res),"strict quartic cap "+next);ok(lt(t,mul(f(2),mul(c,z))),"radial root monotone");
 rows.push({x:x/1000,G_lower:Number(I.G)/Number(S),used_G:g/100000,next_x:next/1000,radial_residual:Number(res[0])/Number(res[1])})
}
let I=integrals(8125);
ok(I.G>353000000000000n&&I.A>745000000000000n&&I.GH>325700000000000n&&I.AH>541000000000000n,"final powers");
ok(lt(div(f(619,1000),f(1)),div(f(3257,10000),f(526,1000))),"high fraction");
const xx=f(8125,1000);ok(lt(add(sq(t),sq(div(xx,f(6)))),sq(f(1375,1000))),"zero score root");
ok(lt(div(add(div(xx,f(6)),f(1375,1000)),f(2)),f(137,100)),"zero score cap");
const t2=f(30,100),g2=f(553,1000);
ok(lt(g2,sq(f(744,1000)))&&lt(sq(f(743,1000)),g2),"deep root bounds");
ok(lt(add(n,mul(f(9,2),sq(add(t2,mul(cu,f(744,1000)))))),mul(f(9),g2)),"deep G cap");
ok(lt(mul(mul(f(9,2),cu),add(div(t2,f(743,1000)),cu)),f(9)),"deep monotone");
ok(lt(div(mul(a2,g2),f(27)),f(21,10000)),"deep high fee");
ok(lt(add(div(sq(t2),mul(f(4),div(f(9),f(6)))),f(21,10000)),f(19,1000)),"deep low fee");
let z0=f(12720,1000);ok(lt(f(0),sub(mul(c,sq(z0)),add(mul(t2,z0),n))),"deep initial");
let deep=[];
for(let [x,g,next] of [[12720,31500,9584],[9584,33980,9270],[9270,34250,9235],[9235,34289,9230]]){
 let J=integrals(x,190);ok(J.G>BigInt(g)*S/100000n,"deep integral "+x);
 let z=f(next,1000),res=sub(add(mul(c,sq(z)),mul(f(8),f(g,100000))),add(mul(t2,z),n));ok(lt(f(0),res),"deep radial "+next);ok(lt(t2,mul(f(2),mul(c,z))),"deep monotone root");
 deep.push({x:x/1000,G_lower:Number(J.G)/Number(S),used_G:g/100000,next_x:next/1000,radial_residual:Number(res[0])/Number(res[1])});
}
let J=integrals(9230,190);ok(J.G>342900000000000n&&J.A>714000000000000n&&J.GH>317000000000000n,"deep final");
return {deep,deepFinal:Object.fromEntries(Object.entries(J).map(([k,v])=>[k,Number(v)/Number(S)])),deepGupper:.553,deepQsqrtUpper:9.230,rows,final:Object.fromEntries(Object.entries(I).map(([k,v])=>[k,Number(v)/Number(S)])),G_upper:.526,Qsqrt_upper:8.125,Iq_over_V_upper:1.37};
}console.log(JSON.stringify(check(),null,2));
