// Exact conditional centering in each latent component; deterministic numerical Gaussian diagnostic only.
const rows=[];let maxratio=0;
function pnorm(atoms,t){let h=0;const step=.004;for(let y=-14;y<=14;y+=step){let m=0,n=0;for(const a of atoms){const z=y-a.x-t*a.d,v=a.w*Math.exp(-z*z/2)/Math.sqrt(2*Math.PI);m+=v;n+=v*a.g}h+=step*n*n/m}return Math.sqrt(h)}
for(let i=0;i<48;i++){const d=.8*Math.pow(.93,i),atoms=[];for(let j=0;j<3;j++){const x=(j-1)*1.7,gw=[.23,.41,.36][j];const xx=[{d:d*(1+.1*j),g:1},{d:-d*(1+.1*j),g:1},{d:0,g:-1},{d:0,g:-1}];for(const a of xx)atoms.push({x,d:a.d,g:a.g,w:gw/4})}const p0=pnorm(atoms,0),p1=pnorm(atoms,1),L=Math.max(...atoms.map(a=>Math.abs(a.d))),v=Math.sqrt(atoms.reduce((s,a)=>s+a.w*a.g*a.g*a.d**4,0)),bound=.5*Math.exp(L*L/2)*Math.sqrt(2+4*L*L+L**4)*v;maxratio=Math.max(maxratio,p1/bound);if(p1>bound+1e-10)throw Error("bound");rows.push({i,d,p0,p1,L,v,bound,normalized:p1/d**2})}
console.log(JSON.stringify({rows,maxratio},null,2));
