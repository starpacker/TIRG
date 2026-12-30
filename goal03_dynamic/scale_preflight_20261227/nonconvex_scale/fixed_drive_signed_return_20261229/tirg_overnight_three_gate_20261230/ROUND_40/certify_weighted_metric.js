
const S=10n**12n,N=500n,tN=117n*N*N,ceil=(a,b)=>(a+b-1n)/b;
function logInvBounds(i){
 let n=N-i,d=N+i,M=22n,L=0n,np=n,dp=d;
 for(let j=0n;j<M;j++){let k=2n*j+1n;L+=2n*S*np/(k*dp);np*=n*n;dp*=d*d}
 let tail=ceil(2n*S*np*d*d,(2n*M+1n)*dp*(d*d-n*n));
 return [L,L+M+tail];
}
function sob(beta){
 let B=BigInt(Math.round(beta*Number(N))),logs=[];
 for(let i=B;i<=N;i++)logs[Number(i)]=logInvBounds(i);
 let total=0n,weighted=0n,trust=[0n,0n],square=0n,lin=0n,vsum=0n,piU=3927n,piD=1250n;
 const kk0=F(B*B,N*N),gm0=Bfun(kk0),fm0=Ffun(kk0),qmin=D(fm0,M(gm0,kk0)),lams=[M(qmin,Q(".65")),M(qmin,Q(".80"))];
 let weights=[],trustW=[[],[]];for(let i=B;i<=N;i++){let ii=i*i,fn=66672n*ii*N*N+5832n*ii*ii-2340n*N**4n;if(fn<=0n)throw Error("nonpositiveF");weights[Number(i)]=ceil(S*40000n*ii*N**4n,(4n*N*N-ii)*fn);let kk=F(ii,N*N),gg=Bfun(kk),ff=Ffun(kk);
 for(let j=0;j<2;j++){let inv=A(D(M(gg,ff),kk),Nn(M(lams[j],P(gg))));if(inv[0]<=0n)throw Error("trust nonpositive");trustW[j][Number(i)]=hi(D(F(1),inv))}}
 for(let i=B;i<N;i++){let li=4500n*i*i-tN;vsum+=ceil(500n*i*i*S,li);lin+=ceil(500n*N*S,li);
 for(let j=B;j<N;j++){let lj=4500n*j*j-tN;
 let dist=i>j+1n?i-j-1n:j>i+1n?j-i-1n:0n,w0=dist>B?dist:B,w1=i+j+2n<N?i+j+2n:N;if(w1<=w0)continue;
 let l=logs[Number(w0)][1]-logs[Number(w1)][0],lo=i*i+j*j,hi=(i+1n)**2n+(j+1n)**2n;
 let val=P=>(w1**4n-w0**4n)*S-4n*P*(w1*w1-w0*w0)*S+4n*P*P*l;
 let J0=val(lo),J1=val(hi),J=J0>J1?J0:J1;if(J<0n)throw Error("J");
 let den=4n*N**4n*li*lj*piD*piD,fac=i*j*250000n*8n*piU*piU;
 total+=ceil(J*fac,den);square+=ceil(l*i*j*250000n*32n*piU*piU,li*lj*piD*piD);
 for(let l0=w0;l0<w1;){let l1=(l0+20n<w1?l0+20n:w1),ll=logs[Number(l0)][1]-logs[Number(l1)][0],vv=P=>(l1**4n-l0**4n)*S-4n*P*(l1*l1-l0*l0)*S+4n*P*P*ll,j0=vv(lo),j1=vv(hi),jj=j0>j1?j0:j1;
 let wt=weights[Number(l0)]>weights[Number(l1)]?weights[Number(l0)]:weights[Number(l1)];weighted+=ceil(jj*fac*wt,den*S);for(let m=0;m<2;m++){let ww=trustW[m][Number(l0)]>trustW[m][Number(l1)]?trustW[m][Number(l0)]:trustW[m][Number(l1)];trust[m]+=ceil(jj*fac*ww,den*S)}l0=l1;}
 }}
 let v=ceil(vsum*4n*piU,N*piD);
 return {beta,N:Number(N),BL_upper:Number(total)/Number(S),BL_scaled:total.toString(),weightedUpper:Number(weighted)/Number(S),weightedScaled:weighted.toString(),trustScaled:trust.map(x=>x.toString()),trustLams:lams.map(a=>a.map(x=>x.toString())),squareScaled:square.toString(),linearScaled:ceil(lin*16n*piU,piD).toString(),varianceUpper:Number(v)/Number(S),varianceScaled:v.toString()};
}

const g=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=g(n,d);return [n/a,d/a]};
const A=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),Nn=a=>[-a[0],a[1]],B=(a,b)=>A(a,Nn(b)),P=a=>M(a,a),C=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=(...a)=>a.reduce(A),prod=(...a)=>a.reduce(M);
const Q=x=>{let [a,b=""]=String(x).split(".");return F(BigInt((a||"0")+b),10n**BigInt(b.length))};
const lo=a=>a[0]*S/a[1],hi=a=>ceil(a[0]*S,a[1]),rootInt=x=>{if(x<2n)return x;let y=1n<<BigInt((x.toString(2).length+1)>>1);while(true){let z=(y+x/y)>>1n;if(z>=y)return y;y=z}};
const rlo=a=>F(rootInt(a[0]*S*S/a[1]),S),rhi=a=>F(rootInt(a[0]*S*S/a[1])+1n,S);const rootCeil=x=>{let y=rootInt(x);return y*y===x?y:y+1n};
const Bfun=k=>B(F(1),M(Q(".25"),k)),Ffun=k=>B(A(M(Q("6.6672"),k),M(Q(".5832"),P(k))),Q(".234"));
 const nlow=Q("3.14159"),nup=Q("3.1416"),ta=Q(".0972"),t=Q(".234"),alo=Q(".31176"),ahi=Q(".31177");
function verify(beta,qmax,bl){
 let be=Q(beta),qm=Q(qmax),b2=P(be),b3=M(be,b2),sig=A(F(BigInt(bl.varianceScaled),S),Q(".00001")),blup=A(F(BigInt(bl.BL_scaled),S),Q(".00001")),nlo=prod(F(4,3),nlow,B(F(1),b3)),nhi=prod(F(4,3),nup,B(F(1),b3));
 let Gu=D(A(nhi,M(t,sig)),F(9)),Glo=D(nlo,A(F(9),M(D(A(P(qm),sig),F(6)),D(M(F(3),B(F(1),be)),B(F(1),b3))))),dg=rhi(rhi(M(F(5,3),P(Gu))));
 let b0=rhi(M(ta,blup)),b1=prod(F(2),ahi,dg),b2coef=D(ahi,F(2)),kin=B(F(9),D(t,P(be))),kroot=rhi(D(F(18),kin)),bfun=x=>sum(b0,M(b1,x),M(b2coef,P(x)));
 let qcap=null;for(let j=1n;j<3000n;j++){let qa=F(j,1000);if(C(P(qa),M(kroot,bfun(qa)))>0n&&C(M(F(2),M(B(F(1),M(kroot,b2coef)),qa)),M(kroot,b1))>0n){qcap=j;break}}
 if(!qcap)throw Error("qcap");
 let kcap=ceil(D(bfun(F(qcap,1000)),kin)[0]*1000n,D(bfun(F(qcap,1000)),kin)[1]);
 // exact common-metric extra K bound; sMetric=1/4, F=6.6672 k + .5832 k^2 - .234
 let slope=Q(".25"),fmet=k=>B(A(M(Q("6.6672"),k),M(Q(".5832"),P(k))),t),gm=k=>B(F(1),M(slope,k)),rmet=k=>D(k,M(gm(k),fmet(k))),qmet=D(fmet(P(be)),M(gm(P(be)),P(be)));
 let rmax=C(rmet(P(be)),rmet(F(1)))>0n?rmet(P(be)):rmet(F(1));
 let wBL=A(F(BigInt(bl.weightedScaled),S),Q(".00002"));let km=rhi(D(M(ta,wBL),qmet)), kmetric=ceil(km[0]*1000n,km[1]);
 for(let j=0;j<2;j++){let l=bl.trustLams[j].map(BigInt),ww=A(F(BigInt(bl.trustScaled[j]),S),Q(".00002")),kb=rhi(D(M(ta,ww),M(F(4),l))),kk=ceil(kb[0]*1000n,kb[1]);if(kk<kmetric)kmetric=kk} 
 if(kmetric<kcap)kcap=kmetric;
 let squareBL=A(F(BigInt(bl.squareScaled),S),Q(".00002")),linBL=A(F(BigInt(bl.linearScaled),S),Q(".00002")),fx=hi(rhi(A(squareBL,M(P(qm),linBL)))),invBeta=hi(D(F(1),be));
 let c0=hi(b0),c1=hi(b1),c2=hi(b2coef),ki=lo(kin),gl=lo(rlo(Glo)),sz=hi(rhi(A(P(qm),sig))),inv2=hi(D(F(1),M(F(2),be))),inv4=hi(D(F(1),M(F(4),be))),aL=lo(alo),minimum=null,arg=null,empty=0,boxes=0;
 for(let i=0n;i<kcap;i++){let iu=i+1n,Kterm=ki*i*i/1000000n,kup=iu*S/1000n,gmin=gl>kup?gl-kup:0n,Gmin=gmin*gmin/S;
 for(let j=0n;j<qcap;j++){let ju=j+1n,Bu=c0+ceil(c1*ju,1000n)+ceil(c2*ju*ju,1000000n),DU=ceil(Bu*iu,1000n)-Kterm-j**4n/72n;if(DU<0n){empty++;continue}
 let Z=rootCeil(6n*DU*S),Cubic=ceil(3n*Z*(sz+ceil(kup*inv2,S)),S)+ceil(ju*ju*iu*inv4,1000000000n),CubicNew=ceil(3n*kup*fx,S)+ceil(3n*Z*ceil(kup*invBeta,S),S)+ceil(ju*ju*iu*inv2,1000000000n),bestCubic=Cubic<CubicNew?Cubic:CubicNew,margin=18n*aL*Gmin/S-bestCubic;
 if(minimum===null||margin<minimum){minimum=margin;arg=[Number(i),Number(j)]}boxes++;
 }}
 return {beta,qmax,F_K:Number(hi(b0))/Number(S),Glo:Number(lo(Glo))/Number(S),Gu:Number(hi(Gu))/Number(S),qcap:Number(qcap)/1000,kcap:Number(kcap)/1000,boxes,empty,metricKcap:Number(kmetric)/1000,FX2:Number(fx)/Number(S),margin:Number(minimum)/Number(S),marginScaled:minimum.toString(),arg,sourceLower:Number(minimum)/Number(S)/18};
}
let tests=[[".20","0"],[".21","0"],[".22","0"],[".224","0"],[".224",".3"],[".23",".5"],[".24","1.0"],[".25","1.2"],[".26","1.5"],[".28","1.9"],[".3","2.2"],[".35","2.6"],[".214","0"],[".216","0"],[".218","0"],[".22",".4"],[".224",".7"],[".23",".9"],[".24","1.3"],[".25","1.5"],[".26","1.7"],[".27","1.7"],[".28","2.1"],[".30","2.5"]];
 let cache={};
 for(let [b,q] of tests){let bl=cache[b]??(cache[b]=sob(Number(b)));try{console.log(JSON.stringify({bl,...verify(b,q,bl)}))}catch(err){console.log(JSON.stringify({b,q,error:String(err)}))}}