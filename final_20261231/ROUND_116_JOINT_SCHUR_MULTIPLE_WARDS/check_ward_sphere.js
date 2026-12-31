// Integer replay of the two-Ward Schur sphere interval. No physical run.
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0n);
const v=(...a)=>a.map(BigInt);
const ws=[[v(1,1,0,0),v(0,1,1,0)],[v(1,0,2,0),v(0,1,1,1)],[v(2,-1,0,1),v(1,1,2,-1)]];
let count=0,strict=0;
for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)for(let d=-3;d<=3;d++){
 const c=v(a,b,d,1),y=v(d,-a,1,b);
 for(const [p,q] of ws){
  const A=dot(p,p),B=dot(p,q),C=dot(q,q),det=A*C-B*B;
  const bil=(s,t,u,w)=>C*s*u-B*(s*w+t*u)+A*t*w;
  const s=dot(p,y),t=dot(q,y),rad=det*dot(c,c)-bil(s,t,s,t);
  for(const z of [v(1,2,3,4),v(2,0,0,0),v(0,1,-1,3),v(-3,1,1,0)]){
   const u=dot(z,p),w=dot(z,q),rem=det*dot(z,z)-bil(u,w,u,w),delta=det*dot(z,y)-bil(u,w,s,t);
   if(rad<0n||rem<0n||delta*delta>rad*rem)throw Error("bound");
   count++;if(rad*rem<det*det*dot(c,c)*dot(z,z))strict++;
  }
 }
}
console.log({count,strict});
