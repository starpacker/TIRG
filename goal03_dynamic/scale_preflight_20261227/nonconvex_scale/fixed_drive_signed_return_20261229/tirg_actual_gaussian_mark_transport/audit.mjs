// Standalone Node numerical derivative regression; diagnostic, not proof.
let maxerr=0,maxratio=0;
for(let j=0;j<48;j++){
 const xs=[-1.8+.03*j,.4+Math.sin(j),2.0-.02*j], vs=[.25+Math.cos(j)*.4,-.7+Math.sin(2*j)*.2,.2], gs=[-.8,.3,.9], ws=[.23,.41,.36];
 const t=.19+.013*j,dt=1e-5;
 function I(t){let H=0,D=0;const step=.004;for(let y=-12;y<=12;y+=step){let m=0,n=0,mp=0,np=0;for(let i=0;i<3;i++){const z=y-xs[i]-t*vs[i],a=ws[i]*Math.exp(-z*z/2)/Math.sqrt(2*Math.PI),v=vs[i]*z;m+=a;n+=a*gs[i];mp+=a*v;np+=a*v*gs[i];}const q=n/m;H+=step*n*q;D+=step*(2*q*np-q*q*mp);}return [H,D]}
 const [H,D]=I(t), numeric=(I(t+dt)[0]-I(t-dt)[0])/(2*dt),a=Math.sqrt(ws.reduce((s,w,i)=>s+w*(gs[i]*vs[i])**2,0)),L=Math.max(...vs.map(Math.abs)),bound=2*Math.sqrt(H)*a+L*H*Math.sqrt(2*Math.log(2/H));
 maxerr=Math.max(maxerr,Math.abs(D-numeric));maxratio=Math.max(maxratio,Math.abs(D)/bound);if(Math.abs(D)>bound+1e-10)throw Error("bound violated");
}
console.log(JSON.stringify({cases:48,maxerr,maxratio}));
