function check(){
 const S=10n**12n,ceil=(n,d)=>(n+d-1n)/d;
 function ceilroot(n){let q=BigInt(Math.ceil(Math.sqrt(Number(n))));while(q*q<n)q++;while(q>0n&&(q-1n)*(q-1n)>=n)q--;return q}
 let sum=0n;for(let i=500n;i<1000n;i++)sum+=ceil(S*i*i,9n*i*i-234000n);
 const integral=ceil(sum*125664n,10000n*1000n);
 if(integral>=740000000000n)throw Error("variance cap");
 const f=(n,d=1)=>[BigInt(n),BigInt(d)],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],div=(a,b)=>[a[0]*b[1],a[1]*b[0]],sq=a=>mul(a,a),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],ok=(s,msg)=>{if(!s)throw Error(msg)};
 const aL=f(31176,100000),aU=f(31177,100000),c=f(8064,1000),nlo=f(365,100),nhi=f(368,100),piL=f(314159,100000),piU=f(31416,10000);
 ok(lt(nlo,mul(piL,f(7,6)))&&lt(mul(piU,f(7,6)),nhi),"shell volume");
 ok(lt(f(12,7),f(174,100)),"limit mean inverse k^2");
 ok(lt(sq(aL),f(972,10000))&&lt(f(972,10000),sq(aU)),"active amplitude");
 ok(lt(div(add(nhi,mul(f(234,1000),f(74,100))),f(9)),f(429,1000)),"gradient variance");
 ok(lt(mul(f(5,3),sq(f(429,1000))),sq(f(554,1000))),"DY4");
 ok(lt(mul(mul(f(2),aU),f(554,1000)),f(348,1000)),"forcing");
 ok(lt(mul(f(5,3),sq(f(429,1000))),sq(sq(f(745,1000))))&&lt(mul(mul(f(2),aU),f(745,1000)),f(465,1000)),"mixed");
 ok(lt(div(aU,f(2)),f(156,1000)),"self");
 ok(lt(div(f(18),c),sq(f(1495,1000))),"y quadratic");
 const B=y=>add(add(f(348,1000),mul(f(465,1000),y)),mul(f(156,1000),sq(y)));
 const ycap=f(165,100),dcap=f(225,1000);
 ok(lt(mul(f(1495,1000),B(ycap)),sq(ycap)),"y cap");
 ok(lt(f(0),sub(mul(f(2),mul(sub(f(1),mul(f(1495,1000),f(156,1000))),ycap)),mul(f(1495,1000),f(465,1000)))),"y monotonic");
 ok(lt(div(B(ycap),c),dcap),"d cap");
 const varcap=add(sq(f(14,10)),f(74,100));
 ok(lt(varcap,sq(f(1644,1000))),"z bound");
 ok(lt(sq(f(610,1000)),div(nlo,add(f(9),mul(div(varcap,f(6)),f(174,100))))),"passive gradient lower");
 let min=null,boxes=0,empty=0,worst=null;
 for(let i=0n;i<225n;i++){const du=i+1n,ix=8064000n*i*i,G=5611680n*(610n-du)**2n;
 for(let j=0n;j<1650n;j++){const yu=j+1n,Bnum=348000000n+465000n*yu+156n*yu*yu;
  const D=Bnum*du-ix-j**4n/72n;
  if(D<0n){empty++;continue}
  const Z=ceilroot(6n*D),C=3n*Z*(1644n+du)*1000n+yu**2n*du*500n,margin=G-C;
  if(min===null||margin<min){min=margin;worst=[Number(i),Number(j)]}boxes++;
 }}
 if(min<=27000000000n)throw Error("strict margin");
 return {variance_integral_upper:Number(integral)/Number(S),boxes,empty,worst_grid_lower_thousandths:worst,margin_scaled_lower:min.toString(),margin:Number(min)/Number(S),uniform_field_difference_lower:0.0015};
}console.log(JSON.stringify(check()));
