// Deterministic algebraic unit test only: Gaussian-mixture toy, no physical samples.
"use strict";
function clean(A){const m=new Map();for(const a of A){let x=Math.round(a.x*1e9)/1e9,y=Math.round(a.y*1e9)/1e9,k=x+","+y;let b=m.get(k);if(b)b.w+=a.w;else m.set(k,{x,y,w:a.w});}return [...m.values()].filter(a=>Math.abs(a.w)>1e-16);}
function add(A,B,c=1){return clean(A.concat(B.map(b=>({...b,w:c*b.w}))));}
function mul(A,B){let C=[];for(let a of A)for(let b of B)C.push({x:a.x+b.x,y:a.y+b.y,w:a.w*b.w*Math.exp(a.x*b.x+a.y*b.y)});return clean(C);}
function mom(n,m){let p=1,q=m;if(n===0)return p;if(n===1)return q;for(let i=2;i<=n;i++){let r=m*q+(i-1)*p;p=q;q=r;}return q;}
function eg(A,i,j){let s=0;for(const a of A)s+=a.w*mom(i,a.x)*mom(j,a.y);return s;}
const alpha=.35,beta=.40;
const p=[{x:alpha,y:beta,w:.5},{x:-alpha,y:-beta,w:.5}];
const q=p.map(a=>({...a,y:-a.y}));const shared=p.map(a=>({...a,y:0}));
const N=add(mul(p,shared),mul(q,shared),-1);
const B0=mul(mul(q,shared),shared),B1=mul(mul(p,shared),shared),Bd=add(B1,B0,-1);
const B2=[mul(B0,B0),add(mul(B0,Bd),mul(B0,Bd)),mul(Bd,Bd)];
const NB=[mul(N,B0),mul(N,Bd)],B=[B0,Bd];
const N2=mul(N,N),c=Math.exp(-(alpha**2+beta**2)/2);
function et(k){return 1/((k+1)*(k+2));}
function integ(arr,r,a,b){return arr.reduce((s,A,k)=>s+et(r+k)*eg(A,a,b),0);}
function cholesky(G,h){let n=h.length,L=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=G[i][j];for(let k=0;k<j;k++)s-=L[i][k]*L[j][k];if(i===j){if(s<=0)throw Error("nonpositive pivot "+s);L[i][j]=Math.sqrt(s);}else L[i][j]=s/L[j][j];}
 let y=[],x=Array(n).fill(0);for(let i=0;i<n;i++){let s=h[i];for(let j=0;j<i;j++)s-=L[i][j]*y[j];y[i]=s/L[i][i];}
 for(let i=n-1;i>=0;i--){let s=y[i];for(let j=i+1;j<n;j++)s-=L[j][i]*x[j];x[i]=s/L[i][i];}return x;
}
function solve(dy,dt){let basis=[];for(let r=0;r<=dt;r++)for(let a=0;a<=dy;a++)for(let b=0;a+b<=dy;b++)basis.push([r,a,b]);
 let h=basis.map(([r,a,b])=>integ(NB,r,a,b)),G=basis.map(([r,a,b])=>basis.map(([s,i,j])=>integ(B2,r+s,a+i,b+j)));
 // positive diagonal scaling makes the small monomial Gram solve better conditioned.
 let d=G.map((row,i)=>Math.sqrt(row[i])),S=G.map((row,i)=>row.map((v,j)=>v/(d[i]*d[j])));
 let coeff=cholesky(S,h.map((v,i)=>v/d[i])).map((v,i)=>v/d[i]);
 let R=integ([N2],0,0,0),L=0;for(let i=0;i<basis.length;i++){let [r,a,b]=basis[i],f=coeff[i];R-=2*f*h[i];L+=2*f*integ([N],r,a,b);
 for(let j=0;j<basis.length;j++){let[s,x,y]=basis[j];R+=f*coeff[j]*G[i][j];L-=f*coeff[j]*integ(B,r+s,a+x,b+y);}}
 if(R<-1e-10)throw Error("negative residual");return {dy,dt,terms:basis.length,lower:L,upper:L+Math.max(0,R)/c**3,residual:R};
}
function direct(step){let s=0,lo=-9,n=Math.round(18/step);for(let i=0;i<n;i++){let x=lo+(i+.5)*step;for(let j=0;j<n;j++){let y=lo+(j+.5)*step;let P=c*Math.cosh(alpha*x+beta*y),Q=c*Math.cosh(alpha*x-beta*y);s+=Math.exp(-(x*x+y*y)/2)/(2*Math.PI)*P*Math.log(P/Q)*step*step;}}return s;}
const out={scope:"synthetic exact-moment algebra unit test, float only; not TIRG data",direct:[.06,.03].map(step=>({step,value:direct(step)})),hierarchy:[[1,0],[2,1],[3,1],[4,2],[5,2],[6,2]].map(([d,t])=>solve(d,t))};
console.log(JSON.stringify(out,null,2));