const S=1000000000n;const B=x=>BigInt(Math.round(x*1e9));const ceil=(a,b)=>(a+b-1n)/b;const sqrU=x=>ceil(x*x,S);const cr=(x,y)=>ceil(x*y,S);const mulD=(x,y)=>x*y/S;function rootInt(x){if(x<2n)return x;let y=1n<<BigInt((x.toString(2).length+1)>>1);while(true){let z=(y+x/y)>>1n;if(z>=y)return y;y=z}}function rootU(x){let r=rootInt(x);return r*r===x?r:r+1n}
function certify(m0,t0,stepZ=.002,stepQ=.01,negative=false){
 const m=B(m0),t=B(t0),n=B(4.189),a=B(.31177),a2=B(.0972),g0=B(.344),maxA=B(4.81),maxZ=B(7.71),maxQ=B(59.38),sz=B(stepZ),sq=B(stepQ),m2=m*m/S,gg=mulD(g0,g0),negA=mulD(5n*a2,gg)/9n,den=6n*S-9n*a2;
 let min=10n**30n,arg=[],tested=0,excl=0;
 for(let zl=m2;zl<maxZ;zl+=sz){let zh=zl+sz<maxZ?zl+sz:maxZ, z2l=zl*zl/S;
 let qmax0=18n*(n+cr(t,zh)-9n*g0+cr(a,rootU(maxA*g0))); if(qmax0>maxQ)qmax0=maxQ;
 for(let ql=z2l;ql<qmax0;ql+=sq){let qh=ql+sq<qmax0?ql+sq:qmax0;
 let AU=ceil((ceil(2n*t*qh,9n*S)+ceil(2n*n*zh,3n*S)-negA)*S,den);if(AU>maxA)AU=maxA;
 let qmax=18n*(n+cr(t,zh)-9n*g0+cr(a,rootU(AU*g0))); if(ql>qmax){excl++;continue}if(qh>qmax)qh=qmax;
 let c=n+cr(t,zh)-ql/18n,r=cr(a,rootU(AU*S)),disc=r*r+36n*c*S;if(disc<0n){excl++;continue}
 let G=ceil((r+rootU(disc))**2n,324n*S); if(G<g0){excl++;continue}
 let margin=mulD(m,zl-18n*t)-rootU((zh-m2)*(qh-z2l))+ (negative?18n*mulD(B(.31176),g0):-18n*cr(a,G));
 if(margin<min){min=margin;arg=[Number(zl)/1e9,Number(qh)/1e9,Number(G)/1e9,Number(AU)/1e9]}tested++;
 }}
 return {negative,m0,t0,stepZ,stepQ,margin:Number(min)/1e9,marginInt:min.toString(),arg,tested,excluded:excl}
}
for(const [m,t,negative] of [[2.38,.234,false],[2.37,.234,false],[2.3,.2,false],[2.2,.175,false],[2.1,.15625,false],[2.11,.234,true],[2.10,.234,true],[2.2,.2,false],[2.16,.15625,false]])console.log(JSON.stringify(certify(m,t,.002,.01,negative)));