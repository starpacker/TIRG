// Arithmetic replay only; no model integration.
const a=.18*Math.sqrt(3), delta=Math.sqrt(3)/120, b=1+delta;
const nlo=4*Math.PI/3*(1-delta)**3,nhi=4*Math.PI/3*b**3;
const kbar=4*Math.PI/4*(b**5/5+delta*b**4/2+delta**2*b**3/3);
const k2bar=4*Math.PI/4*(b**7/7+4*delta*b**6/6+6*delta**2*b**5/5+4*delta**3*b**4/4+delta**4*b**3/3);
const c=.108, b0=.468,t0=.75,T=.175,t=t0+T;
const disc=Math.sqrt(b0*b0+4*c*8.8),rplus=(b0+disc)/(2*c);
const y=rplus+disc/c/Math.expm1(disc*t0);
const budget=17+(b0*17+8.8)*T/3;
const S=.5*(1/T+9*.701+17/6+
  (81*.531+3*.701*17+.234**2)*T/3+18/(36*c));
const C=8/3*Math.expm1(.468*t)/.468;
const zBound=4/12.05;
const variance=3.1/60**3;
const cpsi=.30*(1-variance/(Math.sqrt(.331-variance)-Math.sqrt(.30))**2);
const epsilon=.16,lower=.29,B=.30;
const K=(1-epsilon)*lower+(1/epsilon-1)*B;
const blockProbFail1=.000155/(Math.sqrt(.331-.000155)-.5)**2;
const blockProbFail2=variance/(Math.sqrt(19)-Math.sqrt(17))**2;
const blockC=.2/12+19/11;
const out={nlo,nhi,kbar,k2bar,y,budget,traceScoreUpper:S,C,zBound,variance,cpsi,K,dirichletCoeff:1-3.1*K/6,scalarGap:(1-epsilon)*lower/6,blockProbFail1,blockProbFail2,blockC,blockDirichletCoeff:1-3.1*blockC/6,blockGapCoefficient:1/360};
const assert=(p)=>{if(!p)throw Error("audit inequality failed");};
assert(nlo>4&&nhi<4.4&&kbar<.701&&k2bar<.531&&y<17&&budget<18&&S<12.05&&C<3.1&&zBound>.331&&cpsi>.29&&out.dirichletCoeff>0&&blockProbFail1<.03&&blockProbFail2<.001&&out.blockDirichletCoeff>0);
console.log(JSON.stringify(out,null,2));