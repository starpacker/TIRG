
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
 let total=0n,vsum=0n,piU=3927n,piD=1250n;
 for(let i=B;i<N;i++){let li=4500n*i*i-tN;vsum+=ceil(500n*i*i*S,li);
 for(let j=B;j<N;j++){let lj=4500n*j*j-tN;
 let dist=i>j+1n?i-j-1n:j>i+1n?j-i-1n:0n,w0=dist>B?dist:B,w1=i+j+2n<N?i+j+2n:N;if(w1<=w0)continue;
 let l=logs[Number(w0)][1]-logs[Number(w1)][0],lo=i*i+j*j,hi=(i+1n)**2n+(j+1n)**2n;
 let val=P=>(w1**4n-w0**4n)*S-4n*P*(w1*w1-w0*w0)*S+4n*P*P*l;
 let J0=val(lo),J1=val(hi),J=J0>J1?J0:J1;if(J<0n)throw Error("J");
 total+=ceil(J*i*j*250000n*8n*piU*piU,4n*N**4n*li*lj*piD*piD);
 }}
 let v=ceil(vsum*4n*piU,N*piD);
 return {beta,N:Number(N),BL_upper:Number(total)/Number(S),BL_scaled:total.toString(),varianceUpper:Number(v)/Number(S),varianceScaled:v.toString()};
}

const g=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=g(n,d);return [n/a,d/a]};
const A=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),Nn=a=>[-a[0],a[1]],B=(a,b)=>A(a,Nn(b)),P=a=>M(a,a),C=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=(...a)=>a.reduce(A),prod=(...a)=>a.reduce(M);
const Q=x=>{let [a,b=""]=String(x).split(".");return F(BigInt((a||"0")+b),10n**BigInt(b.length))};
const lo=a=>a[0]*S/a[1],hi=a=>ceil(a[0]*S,a[1]),rootInt=x=>{if(x<2n)return x;let y=1n<<BigInt((x.toString(2).length+1)>>1);while(true){let z=(y+x/y)>>1n;if(z>=y)return y;y=z}};
const rlo=a=>F(rootInt(a[0]*S*S/a[1]),S),rhi=a=>F(rootInt(a[0]*S*S/a[1])+1n,S);const rootCeil=x=>{let y=rootInt(x);return y*y===x?y:y+1n};
const nlow=Q("3.14159"),nup=Q("3.1416"),ta=Q(".0972"),t=Q(".234"),alo=Q(".31176"),ahi=Q(".31177");
function verify(beta,qmax,bl){
 let be=Q(beta),qm=Q(qmax),b2=P(be),b3=M(be,b2),sig=A(F(BigInt(bl.varianceScaled),S),Q(".00001")),blup=A(F(BigInt(bl.BL_scaled),S),Q(".00001")),nlo=prod(F(4,3),nlow,B(F(1),b3)),nhi=prod(F(4,3),nup,B(F(1),b3));
 let Gu=D(A(nhi,M(t,sig)),F(9)),Glo=D(nlo,A(F(9),M(D(A(P(qm),sig),F(6)),D(M(F(3),B(F(1),be)),B(F(1),b3))))),dg=rhi(rhi(M(F(5,3),P(Gu))));
 let b0=rhi(M(ta,blup)),b1=prod(F(2),ahi,dg),b2coef=D(ahi,F(2)),kin=B(F(9),D(t,P(be))),kroot=rhi(D(F(18),kin)),bfun=x=>sum(b0,M(b1,x),M(b2coef,P(x)));
 let qcap=null;for(let j=1n;j<3000n;j++){let qa=F(j,1000);if(C(P(qa),M(kroot,bfun(qa)))>0n&&C(M(F(2),M(B(F(1),M(kroot,b2coef)),qa)),M(kroot,b1))>0n){qcap=j;break}}
 if(!qcap)throw Error("qcap");
 let kcap=ceil(D(bfun(F(qcap,1000)),kin)[0]*1000n,D(bfun(F(qcap,1000)),kin)[1]);
 let c0=hi(b0),c1=hi(b1),c2=hi(b2coef),ki=lo(kin),gl=lo(rlo(Glo)),sz=hi(rhi(A(P(qm),sig))),inv2=hi(D(F(1),M(F(2),be))),inv4=hi(D(F(1),M(F(4),be))),aL=lo(alo),minimum=null,arg=null,empty=0,boxes=0;
 for(let i=0n;i<kcap;i++){let iu=i+1n,Kterm=ki*i*i/1000000n,kup=iu*S/1000n,gmin=gl>kup?gl-kup:0n,Gmin=gmin*gmin/S;
 for(let j=0n;j<qcap;j++){let ju=j+1n,Bu=c0+ceil(c1*ju,1000n)+ceil(c2*ju*ju,1000000n),DU=ceil(Bu*iu,1000n)-Kterm-j**4n/72n;if(DU<0n){empty++;continue}
 let Z=rootCeil(6n*DU*S),Cubic=ceil(3n*Z*(sz+ceil(kup*inv2,S)),S)+ceil(ju*ju*iu*inv4,1000000000n),margin=18n*aL*Gmin/S-Cubic;
 if(minimum===null||margin<minimum){minimum=margin;arg=[Number(i),Number(j)]}boxes++;
 }}
 return {beta,qmax,F_K:Number(hi(b0))/Number(S),Glo:Number(lo(Glo))/Number(S),Gu:Number(hi(Gu))/Number(S),qcap:Number(qcap)/1000,kcap:Number(kcap)/1000,boxes,empty,margin:Number(minimum)/Number(S),marginScaled:minimum.toString(),arg,sourceLower:Number(minimum)/Number(S)/18};
}
let tests=[[".26","0"],[".26",".3"],[".35","1.7"],[".37","1.8"],[".4","2.0"],[".45","2.4"],[".5","2.75"]];
for(let [b,q] of tests){let bl=sob(Number(b));console.log(JSON.stringify({bl,...verify(b,q,bl)}))}
