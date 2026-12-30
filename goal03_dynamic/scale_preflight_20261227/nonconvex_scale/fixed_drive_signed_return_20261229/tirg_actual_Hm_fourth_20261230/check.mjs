function certify(){
 const S=10n**27n,F=(a,b)=>{let z=a/b;return a<0n&&a%b!==0n?z-1n:z},C=(a,b)=>-F(-a,b),d=x=>{let z=String(x),n=z[0]==="-";if(n)z=z.slice(1);let[a,b=""]=z.split(".");return (n?-1n:1n)*(BigInt(a||"0")*S+BigInt((b+"0".repeat(27)).slice(0,27)))};
 const I=x=>{let t=d(x);return[t,t]},add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),mul=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return[F(min(z),S),C(max(z),S)]},sq=a=>[a[0]<=0n&&a[1]>=0n?0n:F(min(a.map(x=>x*x)),S),C(max(a.map(x=>x*x)),S)],div=(a,b)=>{if(b[0]<=0n)throw Error("bad den");let p=a.flatMap(x=>b.map(y=>F(x*S,y))),q=a.flatMap(x=>b.map(y=>C(x*S,y)));return[min(p),max(q)]},sc=(a,n)=>mul(a,I(String(n)));
 function isqrt(a){if(a<0n)throw Error("sqrt");if(a<2n)return a;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){let y=(x+a/x)/2n;if(y>=x)return x;x=y}}
 function sqrt(a){let x=isqrt(a[0]*S),y=isqrt(a[1]*S);return[x,y*y===a[1]*S?y:y+1n]}
 let modes=[],weights=new Map;for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)for(let k=-3;k<=3;k++){let n=i*i+j*j+k*k;if(n>0&&n<=9){let v=div(I("1"),sc(add(I("2.974"),I(String(9*n))),3)),key=[i,j,k].join(",");modes.push({k:[i,j,k],key,n,v});weights.set(key,v)}}
 const zero=I("0"),get=k=>weights.get(k.join(",")),plus=(k,l)=>k.map((x,i)=>x+l[i]),minus=(k,l)=>k.map((x,i)=>x-l[i]),nplus=(k,l)=>k.map((x,i)=>-x-l[i]);
 let convol=new Map,s3=zero,i210=zero,i111=zero,count=0;for(let x of modes){let w=zero;for(let y of modes){let z=get(minus(x.k,y.k));if(z)w=add(w,mul(y.v,z))}convol.set(x.key,w);s3=add(s3,mul(x.v,w));i210=add(i210,mul(sq(x.v),sq(w)))}
 for(let x of modes)for(let y of modes){let r=get(nplus(x.k,y.k));if(!r)continue;let pre=mul(mul(x.v,y.v),r);for(let z of modes){let p=get(minus(x.k,z.k)),q=get(plus(y.k,z.k));if(p&&q){i111=add(i111,mul(pre,mul(z.v,mul(p,q))));count++}}}
 let VC=sc(s3,6),C4=add(add(sc(sq(VC),3),sc(i210,1944)),sc(i111,1296)),r3=div(VC,I("324")),M3=div(C4,I("104976")),a=sc(sqrt(I("3")),".18"),sigma=I(".4251917227372341");
 // Independently enumerate allowed Wick vertex pairings (12 legs, 4 groups of 3; no internal pairs).
 let counts=new Map;function pair(rest,edges){if(!rest.length){let a=edges[0][1],b=edges[0][2],c=edges[0][3],key=[a,b,c].sort((x,y)=>y-x).join(",");if(a!==edges[2][3]||b!==edges[1][3]||c!==edges[1][2])throw Error("opposite");counts.set(key,(counts.get(key)||0)+1);return}let i=rest[0],vi=Math.floor(i/3);for(let j=1;j<rest.length;j++){let w=rest[j],vj=Math.floor(w/3);if(vi===vj)continue;edges[vi][vj]++;edges[vj][vi]++;pair(rest.slice(1,j).concat(rest.slice(j+1)),edges);edges[vi][vj]--;edges[vj][vi]--}}
 pair([...Array(12).keys()],Array.from({length:4},()=>Array(4).fill(0)));if(counts.get("3,0,0")!==108||counts.get("2,1,0")!==1944||counts.get("1,1,1")!==1296)throw Error("pair counts");
 const num=z=>Number(z)/Number(S),fmt=a=>a.map(num),rows=[];
 for(let m of ["0.333387860614901575","0.618085383009601685"]){let r2=zero,sum4=zero;for(let {n,v} of modes){let coeff=mul(sub(mul(a,div(I(String(n)),I("9"))),div(I(m),I("6"))),v),z=sq(coeff);r2=add(r2,sc(z,2));sum4=add(sum4,sq(z))}
 let M2=add(sc(sq(r2),3),sc(sum4,48)),fourth=add(add(M2,M3),sc(sqrt(mul(M2,M3)),6)),variance=add(r2,r3),varsq=sub(fourth,sq(variance)); // upper bound, lower may be truncated (positive here)
 if(varsq[0]<0n)varsq[0]=0n;let upper=add(variance,mul(sigma,sqrt(varsq)))[1];let vp=sc([upper,upper],27)[1],ratio=div([upper,upper],div(I(".3022081073"),I("3")))[1];
 rows.push({m,r2:fmt(r2),r3:fmt(r3),M2:fmt(M2),M3:fmt(M3),fourthUpper:num(fourth[1]),actualVarUpper:num(upper),VPUpper:num(vp),ratioUpper:num(ratio)});
 if(upper>=d(".000577")||vp>=d(".01558")||ratio>=d(".00573"))throw Error("target");
 }
 return {R:3,modeCount:modes.length,K4FeasibleTriples:count,wickPairings:Object.fromEntries(counts),s3:fmt(s3),i210:fmt(i210),i111:fmt(i111),VC:fmt(VC),C4:fmt(C4),rows,combined:{actualP_upper:.000577,VP_upper:.01558,P_over_S_upper:.00573}}
}
console.log(JSON.stringify(certify(),null,2));
