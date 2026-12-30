function main(R){
// Exact rational symbolic transport on R3 common a,b cosine slice. No stochastic solves.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error('zero denom');let g=gcd(n,d);return [n/g,d/g]};
const Z=F(0),O=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>F(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),zero=a=>a[0]===0n,str=a=>a[1]===1n?a[0].toString():a[0]+'/'+a[1],sum=a=>a.reduce(add,Z);
const vecAdd=(a,b)=>a.map((x,i)=>add(x,b[i])),vecSub=(a,b)=>a.map((x,i)=>sub(x,b[i])),vs=(a,c)=>a.map(x=>mul(x,c)),mv=(A,x)=>A.map(r=>sum(r.map((v,i)=>mul(v,x[i])))),madd=(A,B)=>A.map((r,i)=>vecAdd(r,B[i])),msub=(A,B)=>A.map((r,i)=>vecSub(r,B[i])),ms=(A,c)=>A.map(r=>vs(r,c)),dotv=(a,b)=>sum(a.map((x,i)=>mul(x,b[i])));
function solve(A,b){let n=b.length,M=A.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;while(k<n&&zero(M[k][j]))k++;if(k===n)throw Error('singular '+j);[M[k],M[j]]=[M[j],M[k]];let p=M[j][j];for(let l=j;l<=n;l++)M[j][l]=div(M[j][l],p);for(let i=0;i<n;i++)if(i!==j&&!zero(M[i][j])){let q=M[i][j];for(let l=j;l<=n;l++)M[i][l]=sub(M[i][l],mul(q,M[j][l]));}}return M.map(r=>r[n])}
const key=(x,y)=>x+','+y,xy=k=>k.split(',').map(Number),ret=p=>p[0]**2+p[1]**2<=R*R,odd=p=>Math.abs(p[0])%2===1,even=p=>!odd(p),dot=(p,q)=>p[0]*q[0]+p[1]*q[1];
const bas=[];for(let i=0;i<=R;i++)for(let j=-R;j<=R;j++)if(ret([i,j])&&(i>0||j>=0))bas.push([i,j]);const E=bas.filter(odd),H=bas.filter(even),EN=E.length,HN=H.length;
const cos=p=>p[0]===0&&p[1]===0?{['0,0']:O}:{[key(...p)]:F(1,2),[key(-p[0],-p[1])]:F(1,2)};
function da(...a){let r={};for(let d of a)for(let [p,v] of Object.entries(d))r[p]=add(r[p]||Z,v);return r}
const ds=(a,c)=>Object.fromEntries(Object.entries(a).map(([p,v])=>[p,mul(v,c)]));
function dm(a,b,fac=(p,q)=>1){let r={};for(let [p,u] of Object.entries(a))if(!zero(u))for(let [q,v] of Object.entries(b))if(!zero(v)){let p0=xy(p),q0=xy(q),z=key(p0[0]+q0[0],p0[1]+q0[1]);r[z]=add(r[z]||Z,mul(mul(u,v),F(fac(p0,q0))));}return r}
const P=(a,pred=p=>true)=>Object.fromEntries(Object.entries(a).filter(([k,v])=>ret(xy(k))&&pred(xy(k))&&!zero(v)));
const K=a=>Object.fromEntries(Object.entries(a).map(([p,v])=>[p,mul(F(9*dot(xy(p),xy(p))),v)]));
const tv=(d,bas)=>bas.map(p=>mul(d[key(...p)]||Z,F(p[0]===0&&p[1]===0?1:2)));
const td=(v,bas)=>da(...bas.map((p,i)=>ds(cos(p),v[i])));
const int=(a,b)=>dm(a,b)['0,0']||Z;
function Hmat(x,base){let cols=base.map(p=>tv(P(ds(dm(dm(x,x),cos(p)),F(3))),base));return base.map((p,i)=>cols.map(c=>c[i]))}
const G=x=>P(dm(dm(x,x),x));
function B(x,v){let beta=P(dm(x,x,(p,q)=>-9*dot(p,q)));let j=P(ds(dm(x,K(x)),F(-2)));return v==='beta'?beta:v==='J'?j:da(ds(beta,F(-1)),ds(j,F(-1)))}
function DB(x,w,v){let beta=P(dm(x,w,(p,q)=>-18*dot(p,q)));let j=P(ds(da(dm(w,K(x)),dm(x,K(w))),F(-2)));return v==='beta'?beta:v==='J'?j:da(ds(beta,F(-1)),ds(j,F(-1)))}
function DBt(x,g,v){let beta=P(dm(g,x,(p,q)=>18*dot([p[0]+q[0],p[1]+q[1]],q)));let j=P(ds(da(dm(g,K(x)),K(dm(g,x))),F(-2)));return v==='beta'?beta:v==='J'?j:da(ds(beta,F(-1)),ds(j,F(-1)))}
function Rfun(x,vertex){return tv(da(P(ds(dm(dm(x,x),B(x,vertex)),F(3))),DBt(x,G(x),vertex)),H)}
const a=cos([1,0]),b=cos([1,1]),c=cos([1,2]),geti=p=>E.findIndex(q=>key(...p)===key(...q)),ia=geti([1,0]),ib=geti([1,1]),ic=geti([1,2]),hids=E.map((_,i)=>i).filter(i=>i!==ia&&i!==ib),alpha=F(3,4);
const HE=Hmat(b,E),HH=Hmat(b,H);
const small=hids.map(i=>hids.map(j=>HE[i][j]));const y1=solve(small,hids.map(i=>neg(HE[i][ia])));let kv=E.map((_,i)=>i===ia?O:i===ib?Z:y1[hids.indexOf(i)]),k=td(kv,E);
const g2=tv(P(ds(dm(b,dm(k,k)),F(3))),E);const y2=solve(small,hids.map(i=>neg(g2[i])));let lv=E.map((_,i)=>i===ia||i===ib?Z:y2[hids.indexOf(i)]),ell=td(lv,E);
for(let i of hids){if(!zero(tv(G(b),E)[i])||!zero(mv(HE,kv)[i])||!zero(add(mv(HE,lv)[i],g2[i])))throw Error('hidden minimizer Taylor check')}
const pp=kv.flatMap((x,i)=>zero(x)?[]:[i]);for(let seen=0;seen<pp.length;seen++){let i=pp[seen];for(let j=0;j<EN;j++)if(!pp.includes(j)&&!zero(HE[j][i]))pp.push(j)};pp.sort((a,b)=>a-b);
function der1(fun,d){let m1=fun(da(b,d)),p1=fun(da(b,ds(d,F(-1)))),m2=fun(da(b,ds(d,F(2)))),p2=fun(da(b,ds(d,F(-2))));return vs(vecSub(vs(vecSub(m1,p1),F(8)),vecSub(m2,p2)),F(1,12))}
function der2diag(fun,d){let m1=fun(da(b,d)),p1=fun(da(b,ds(d,F(-1)))),m2=fun(da(b,ds(d,F(2)))),p2=fun(da(b,ds(d,F(-2))));return vs(vecSub(vecSub(vs(vecAdd(m1,p1),F(16)),vecAdd(m2,p2)),vs(fun(b),F(30))),F(1,12))}
const der2=(fun,u,v)=>vs(vecSub(der2diag(fun,da(u,v)),der2diag(fun,da(u,ds(v,F(-1))))),F(1,4));
const flatten=A=>A.flat(),unflat=v=>H.map((_,i)=>v.slice(i*HN,(i+1)*HN)),Hfun=x=>flatten(Hmat(x,H));
function run(vertex){let R0=Rfun(b,vertex);let d0=solve(HH.map((r,i)=>r.map((x,j)=>add(x,i===j?mul(F(2),alpha):Z))),R0);
let RHS1=E.map(p=>{let d=cos(p);return vecSub(der1(x=>Rfun(x,vertex),d),mv(unflat(der1(Hfun,d)),d0))});
let A1=[],B1=[];for(let i=0;i<HN;i++)for(let j=0;j<EN;j++){let row=[];for(let p=0;p<HN;p++)for(let q=0;q<EN;q++)row.push(add(q===j?add(HH[i][p],i===p?alpha:Z):Z,i===p?HE[q][j]:Z));A1.push(row);B1.push(RHS1[j][i])};let D=solve(A1,B1);const Dm=H.map((_,i)=>D.slice(i*EN,(i+1)*EN));const Dfn=v=>mv(Dm,v);
let pairs=[];for(let i=0;i<pp.length;i++)for(let j=i;j<pp.length;j++)pairs.push([pp[i],pp[j]]);const NP=pairs.length;let pid=(i,j)=>pairs.findIndex(([a,b])=>(i===a&&j===b)||(j===a&&i===b));
let RHS2=pairs.map(([i,j])=>{let u=cos(E[i]),v=cos(E[j]),du=Dfn(E.map((_,p)=>p===i?O:Z)),dv=Dfn(E.map((_,p)=>p===j?O:Z));return vecSub(vecSub(vecSub(vecSub(der2(x=>Rfun(x,vertex),u,v),mv(unflat(der2(Hfun,u,v)),d0)),mv(unflat(der1(Hfun,u)),dv)),mv(unflat(der1(Hfun,v)),du)),Dfn(der2(x=>tv(G(x),E),u,v)))});
let A2=[],B2=[];for(let i=0;i<HN;i++)for(let p=0;p<NP;p++){let [u,v]=pairs[p],row=[];for(let a=0;a<HN;a++)for(let b=0;b<NP;b++){let x=b===p?HH[i][a]:Z;if(i===a)for(let j of pp){if(pid(j,v)===b)x=add(x,HE[j][u]);if(pid(u,j)===b)x=add(x,HE[j][v])}row.push(x)}A2.push(row);B2.push(RHS2[p][i])}let T=solve(A2,B2),Tk=H.map((_,i)=>sum(pairs.map(([a,b],p)=>mul(T[NP*i+p],mul(F(a===b?1:2),mul(kv[a],kv[b]))))));
let dl=Dfn(lv),d1=Dfn(kv),d2=vecAdd(dl,vs(Tk,F(1,2)));
let H1=unflat(der1(Hfun,k)),H2=madd(unflat(der1(Hfun,ell)),ms(unflat(der2(Hfun,k,k)),F(1,2)));
let w0=solve(HH,d0),w1=solve(HH,vecSub(d1,mv(H1,w0))),w2=solve(HH,vecSub(vecSub(d2,mv(H1,w1)),mv(H2,w0)));
let db2=da(DB(b,td(w2,H),vertex),DB(k,td(w1,H),vertex),DB(ell,td(w0,H),vertex));
let test= int(b,db2);
let dt=add(add(int(td(vs(d0,F(2)),H),td(w2,H)),int(td(d1,H),td(w1,H))),int(td(dl,H),td(w0,H)));
let C2=sub(test,dt);
if(vertex==='lambda'){if(!zero(C2))throw Error('gradient control failed '+str(C2));let bf=x=>tv(B(x,vertex),H);let chk=[vecSub(d0,bf(b)),vecSub(d1,der1(bf,k)),vecSub(d2,vecAdd(der1(bf,ell),vs(der2(bf,k,k),F(1,2))))];if(chk.some(v=>v.some(x=>!zero(x))))throw Error('gradient score failed')}
for(let d of E.map(cos).concat(H.map(cos))){let z=G(b);let test=add(int(z,DB(da(b,k),d,vertex)),neg(int(DBt(da(b,k),z,vertex),d)));if(!zero(test))throw Error('adjoint')}

return {vertex,k:kv.map(str),ell:lv.map(str),d0:d0.map(str),d1:d1.map(str),d2:d2.map(str),dl:dl.map(str),test:str(test),score:str(dt),C2:str(C2),normalized_u1:str(mul(C2,F(12)))}
}
const results=['J','beta','lambda'].map(run);return {R,E,H,results}

}
console.log(JSON.stringify([main(3),main(4)],null,2));