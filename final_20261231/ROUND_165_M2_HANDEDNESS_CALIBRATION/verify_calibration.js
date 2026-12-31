// Discrete reversed probability pair: arithmetic check of the calibration law, not a physical simulation.
const p=[.4,.1,.3,.2],rev=[1,0,3,2],q=rev.map(i=>p[i]),m=p.map((x,i)=>(x+q[i])/2),v=p.map((x,i)=>(x-q[i])/(x+q[i]));
const kl=(a,b)=>a.reduce((s,x,i)=>s+x*Math.log(x/b[i]),0);
const tv=(a,b)=>a.reduce((s,x,i)=>s+Math.abs(x-b[i]),0)/2;
const i1=kl(p,q),t1=tv(p,q),d2=m.reduce((s,x,i)=>s+x*v[i]**2,0);
let rows=[];
for(const eta of [0,.01,.1,.3,.6,.9,.999]){
 const a=p.map((x,i)=>(1+eta)*x/2+(1-eta)*q[i]/2),b=q.map((x,i)=>(1+eta)*x/2+(1-eta)*p[i]/2);
 const I=kl(a,b),formula=2*eta*m.reduce((s,x,i)=>s+x*v[i]*Math.atanh(eta*v[i]),0),T=tv(a,b),ceiling=eta*Math.log((1+eta)/(1-eta));
 const checks=[Math.abs(I-formula)<1e-14,Math.abs(T-eta*t1)<1e-14,I+1e-14>=2*eta**2*d2,I<=eta**2*i1+1e-14,I<=ceiling+1e-14,(1-T)/2+1e-14>=(1-eta)/2];
 if(!checks.every(Boolean))throw Error("audit failed");rows.push({eta,I,T,ceiling,checks});
}
console.log(JSON.stringify({rows,checks:rows.length*6},null,2));
