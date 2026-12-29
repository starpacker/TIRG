// Deterministic finite-chain algebra diagnostics, not M1 observations.
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)/a.length, mv=(A,x)=>A.map(row=>row.reduce((s,v,i)=>s+v*x[i],0)), solve=(A,b)=>{A=A.map((r,i)=>[...r,b[i]]);let n=b.length;for(let i=0;i<n;i++){let k=i;for(let j=i+1;j<n;j++)if(Math.abs(A[j][i])>Math.abs(A[k][i]))k=j;[A[k],A[i]]=[A[i],A[k]];let t=A[i][i];A[i]=A[i].map(v=>v/t);for(let j=0;j<n;j++)if(j!==i){let s=A[j][i];A[j]=A[j].map((v,k)=>v-s*A[i][k])}}return A.map(r=>r[n])};
let cases=0,maxRatio=0,results=[];for(let m=3;m<=9;m++)for(let k=0;k<5;k++){
 const epsilon=.01*(k+1),period=.17+.1*k,back=.03+.007*k,forward=1-period-back-epsilon;const P=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>epsilon/m+(j===i?period:0)+(j===(i+1)%m?forward:0)+(j===(i+m-1)%m?back:0)));
 const d=.004*(k+1);P[0][0]-=d;P[1][1]-=d;P[0][1]+=d;P[1][0]+=d;
 const W=P.map((r,i)=>r.map((v,j)=>(v-P[j][i])/(v+P[j][i])));
 let H=P.reduce((s,r,i)=>s+r.reduce((z,v,j)=>z+v*W[i][j]**2,0),0)/m;const a=P.map((r,i)=>r.reduce((s,v,j)=>s+v*W[i][j],0)-H),b=P.map((r,j)=>P.reduce((s,rr,i)=>s+rr[j]*W[i][j],0)-H);
 for(let n of [1,2,5,13,50,130]){
  let M=P.map((r,i)=>r.map((v,j)=>(i===j?1+1/n:0)-(v+P[j][i])/2));
  let A=dot(a,solve(M,a)),B=dot(b,solve(M,b));let v=n*(H-H*H),x=a;for(let j=1;j<n;j++){v+=2*(n-j)*dot(b,x);x=mv(P,x)}
  let bound=Math.min((Math.sqrt(n*H)+3*Math.sqrt(n*A))**2,(Math.sqrt(n*H)+3*Math.sqrt(n*B))**2);
  if(v>bound+1e-10)throw Error("bad");maxRatio=Math.max(maxRatio,v/bound);cases++;results.push({m,k,n,H,A,B,var:v,bound});
 }
}
console.log(JSON.stringify({cases,maxRatio,results},null,2));
