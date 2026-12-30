const S=10n**12n;
const f=(n,d=1)=>[BigInt(n),BigInt(d)],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],div=(a,b)=>[a[0]*b[1],a[1]*b[0]],sq=a=>mul(a,a),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],num=a=>Number(a[0])/Number(a[1]),ok=(b,m)=>{if(!b)throw Error(m)};
const a2=f(972,10000),c=sub(f(1,18),div(a2,f(16)));
function rootCap(n,t,g){
 let v=Math.ceil(1000*(num(t)+Math.sqrt(num(sq(t))+4*num(c)*(num(n)-8*num(g))))/(2*num(c)))+1;
 let z=f(v,1000);while(!lt(f(0),sub(add(mul(c,sq(z)),mul(f(8),g)),add(mul(t,z),n)))){v++;z=f(v,1000)}
 ok(lt(t,mul(f(2),mul(c,z))),"radial root monotone");return v;
}
function calc(R,t){
 let ks=[];for(let i=-R;i<=R;i++)for(let j=-R;j<=R;j++)for(let k=-R;k<=R;k++){let s=i*i+j*j+k*k;if(s<=R*R)ks.push(s)}
 const V=R**3,n=f(ks.length,V);
 const gc=div(add(n,div(sq(t),mul(f(4),c))),f(8)); // crude exact G cap
 function moments(x){
  let g=0n,z=0n;
  for(const k0 of ks){if(!k0)continue;const k=f(k0,R*R),L=add(mul(f(9),k),div(f(x,1000),f(6)));
   let fee=div(mul(a2,gc),f(27));
   if(lt(mul(f(9),k),t))fee=add(fee,div(sq(t),mul(f(4),L)));
   let p=div(f(1),add(L,fee)),a=div(p,f(V)),b=mul(k,a);
   z+=S*a[0]/a[1];g+=S*b[0]/b[1];
  }return {g:f(g,S),z:f(z,S)}
 }
 let x=rootCap(n,t,f(0)),history=[];
 for(let j=0;j<12;j++){const m=moments(x),next=rootCap(n,t,m.g);
  history.push({x:x/1000,g:num(m.g),z:num(m.z),next:next/1000});if(next>=x)break;x=next;}
 const m=moments(x),xx=f(x,1000),L=sub(div(xx,f(6)),t),B=add(sub(sq(t),div(mul(t,m.z),f(3))),sq(div(xx,f(6))));
 let root=Math.ceil(10000*Math.sqrt(num(B)))+1;while(!lt(B,sq(f(root,10000))))root++;
 let I=div(add(L,f(root,10000)),f(2));
 let cap=Math.ceil(1000*num(I))+1;ok(lt(I,f(cap,1000)),"score cap");
 return {R,t:num(t),N:ks.length,x_cap:x/1000,G_lower:num(m.g),Z_lower:num(m.z),Iq_over_V_cap:cap/1000,history};
}
let rows=[];for(let R of [4,5,6])for(let t of [f(234,1000),f(20,100),f(175,1000),f(15625,100000)])rows.push(calc(R,t));console.log(JSON.stringify(rows,null,2));
