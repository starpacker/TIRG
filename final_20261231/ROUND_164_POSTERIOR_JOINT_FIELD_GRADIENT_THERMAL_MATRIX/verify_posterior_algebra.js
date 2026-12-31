// Pure rational arithmetic audit of the R163 conditional moment algebra.
const q=(n,d=1n)=>[BigInt(n),BigInt(d)],add=([n,d],[a,b])=>[n*b+a*d,d*b],neg=([n,d])=>[-n,d],sub=(a,b)=>add(a,neg(b)),mul=([n,d],[a,b])=>[n*a,d*b],eq=(a,b)=>sub(a,b)[0]===0n,zero=q(0),one=q(1),sum=xs=>xs.reduce(add,zero);
const vAdd=(v,w)=>v.map((x,i)=>add(x,w[i])),vSub=(v,w)=>v.map((x,i)=>sub(x,w[i])),scale=(a,v)=>v.map(x=>mul(a,x)),dot=(v,w)=>sum(v.map((x,i)=>mul(x,w[i]))),outer=(v,w)=>v.map(x=>scale(x,w)),mv=(A,x)=>A.map(r=>dot(r,x)),mAdd=(A,B)=>A.map((r,i)=>vAdd(r,B[i])),mSub=(A,B)=>A.map((r,i)=>vSub(r,B[i])),mm=(A,B)=>A.map(r=>B[0].map((_,j)=>dot(r,B.map(rr=>rr[j])))),ident=[[one,zero],[zero,one]],avgV=(V,p)=>V.map((v,j)=>scale(p[j],v)).reduce(vAdd),avgM=(V,p)=>V.map((v,j)=>v.map(r=>scale(p[j],r))).reduce(mAdd);
const p=[q(1,6),q(1,3),q(1,2)],X=[[q(2),q(-1)],[q(1,2),q(3)],[q(-3,2),q(2)]],b=[[q(-2),q(1,3)],[q(7,5),q(-3)],[q(1,9),q(-2,5)]],units=[[q(1),zero],[q(3,5),q(4,5)],[q(-4,5),q(3,5)]],U=units.map(v=>outer(v,v)),R=avgM(U,p),S=mSub(R.map(r=>scale(q(2),r)),mm(R,R)),M=[[one,zero],[zero,q(25,22)]],D=q(1,17),m=avgV(X,p),eb=avgV(b,p);
const evals=[[q(1),q(2)],[q(2),q(-1)],[q(-3,2),q(4,3)]],checks=[];
for(const e of evals){
 let a=mv(M,e),Y=X.map(x=>dot(a,x)),yh=dot(a,m),w=Y.map(y=>sub(y,yh)),Mb=b.map(bb=>dot(a,bb));
 let meanC=dot(a,eb),coeff=mv(mSub(ident,R),a);
 let driftRaw=add(mul(q(2),sum(Y.map((y,i)=>mul(p[i],mul(y,Mb[i]))))),mul(q(2),mul(D,dot(a,a))));
 let driftMean=add(mul(q(2),mul(yh,meanC)),mul(q(2),mul(D,dot(coeff,coeff))));
 let drift1=add(mul(q(2),sum(w.map((y,i)=>mul(p[i],mul(y,Mb[i]))))),mul(q(2),mul(D,dot(a,mv(S,a)))));
 let rawNoise=avgV(Y.map((y,i)=>scale(y,mv(mSub(ident,U[i]),a))),p);
 let meanNoise=scale(yh,coeff);
 let z=avgV(w.map((w,i)=>scale(w,mv(U[i],a))),p);
 let noise1=scale(q(-1),z);
 checks.push(eq(sub(driftRaw,driftMean),drift1),vSub(rawNoise,meanNoise).every((x,i)=>eq(x,noise1[i])));
 let B=sum(w.map((y,i)=>mul(p[i],mul(y,y)))),r=dot(a,mv(R,a)),M0=dot(e,m);
 let crossDirect=mul(q(8),mul(D,mul(M0,dot(mv(mSub(ident,R),e),vSub(rawNoise,meanNoise)))));
 let cross1=mul(q(-8),mul(D,mul(M0,dot(mv(mSub(ident,R),e),z))));
 checks.push(eq(crossDirect,cross1),sub(mul(B,r),dot(z,z))[0]>=0n);
}
if(!checks.every(Boolean))throw Error("algebra audit failed");
console.log(JSON.stringify({checks,all:checks.every(Boolean)}));
