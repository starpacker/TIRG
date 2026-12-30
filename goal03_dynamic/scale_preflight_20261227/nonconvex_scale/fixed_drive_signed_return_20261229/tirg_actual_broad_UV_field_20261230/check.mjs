function check(){
 const S=10n**12n,ceil=(n,d)=>(n+d-1n)/d;
 function ceilroot(n){let q=BigInt(Math.ceil(Math.sqrt(Number(n))));while(q*q<n)q++;while(q>0n&&(q-1n)*(q-1n)>=n)q--;return q}
 let sum=0n;for(let i=700n;i<1000n;i++)sum+=ceil(S*i*i,9n*i*i-234000n);
 const integral=ceil(sum*125664n,10000n*1000n);
 if(integral>=440000000000n)throw Error("variance cap");
 // All remaining scalar constants rational, inequalities checked by exact integer multiplication.
 const f=(n,d=1)=>[BigInt(n),BigInt(d)], add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]], sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],div=(a,b)=>[a[0]*b[1],a[1]*b[0]],sq=a=>mul(a,a),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],ok=(s,msg)=>{if(!s)throw Error(msg)};
 const aL=f(31176,100000),aU=f(31177,100000),c=f(4176,1000),nlo=f(274,100),nhi=f(277,100),piL=f(314159,100000),piU=f(31416,10000);
 const fracVol=mul(f(4,3),sub(f(1),mul(f(7,10),sq(f(7,10)))));
 ok(lt(nlo,mul(piL,fracVol))&&lt(mul(piU,fracVol),nhi),"shell volume");
 ok(lt(sq(aL),f(972,10000))&&lt(f(972,10000),sq(aU)),"active amplitude");
 ok(lt(div(add(nhi,mul(f(234,1000),f(44,100))),f(9)),f(32,100)),"gradient variance");
 ok(lt(mul(f(5,3),sq(f(32,100))),sq(f(414,1000))),"DY4");
 ok(lt(mul(f(15),mul(f(44,100),sq(f(44,100)))),sq(f(1132,1000))),"Y6");
 ok(lt(add(mul(aU,f(414,1000)),div(f(1132,1000),f(18))),f(193,1000)),"forcing");
 ok(lt(mul(f(5,3),sq(f(32,100))),sq(sq(f(644,1000))))&&lt(mul(mul(f(2),aU),f(644,1000)),f(402,1000)),"mixed");
 ok(lt(div(aU,f(2)),f(156,1000)),"self");
 ok(lt(div(f(18),c),sq(f(2077,1000))),"y quadratic");
 const B=y=>add(add(f(193,1000),mul(f(402,1000),y)),mul(f(156,1000),sq(y)));
 const ycap=f(165,100),xcap=f(307,1000);
 ok(lt(mul(f(2077,1000),B(ycap)),sq(ycap)),"y cap");
 ok(lt(f(0),sub(mul(f(2),mul(sub(f(1),mul(f(2077,1000),f(156,1000))),ycap)),mul(f(2077,1000),f(402,1000)))),"y monotonic");
 ok(lt(div(B(ycap),c),xcap),"x cap");
 ok(lt(f(44,100),sq(f(664,1000)))&&lt(sq(f(551,1000)),div(nlo,f(9))),"norm bounds");
 let min=null,boxes=0,empty=0,worst=null;
 for(let i=0n;i<307n;i++){const xu=i+1n,ix=4176000n*i*i,G=5611680n*(551n-xu)**2n;
 for(let j=0n;j<1650n;j++){const yu=j+1n,Bnum=193000000n+402000n*yu+156n*yu*yu;
  const D=Bnum*xu-ix-j**4n/72n;
  if(D<0n){empty++;continue}
  const Z=ceilroot(6n*D),C=3n*Z*(1328n+xu)*500n+yu**2n*xu*250n,margin=G-C;
  if(min===null||margin<min){min=margin;worst=[Number(i),Number(j)]}boxes++;
 }}
 if(min<=180000000000n)throw Error("strict margin");
 console.log(JSON.stringify({variance_integral_upper:Number(integral)/Number(S),boxes,empty,worst_grid_lower_thousandths:worst,margin_scaled_lower:min.toString(),margin:Number(min)/Number(S),uniform_field_lower:0.01}));
}
check();