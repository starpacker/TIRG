from signed import *
from functools import lru_cache
import json
# Joint high conservative comparison: exact stationary weighted constraints.
# Covers mean of either sign and all tau in [-t,0].
def cert(t,ell,betas,margin,kmax):
 kk=kmax*kmax
 gu=Q('.526');gl=Q('.353');qcap=Q('8.125')**2;data=grid(gu)
 @lru_cache(maxsize=None)
 def pair(lam,y): return floor_pair(data,lam,y)
 ks=list(map(F,[8,12,16,24,32,48,64,96,128,162]))
 best={b:F(100) for b in betas};arg={};n=0
 # lambda lower used jointly with tau; z step 1/40, t step 1/200
 for i in range(326):
  zl=F(i,40);zh=min(root(qcap),zl+F(1,40))
  if zl>=zh:continue
  for jT in range(ceil(t*200)):
   tl=F(jT,200);th=min(t,tl+F(1,200))
   zs=max(zl,6*(ell+tl))
   if zs>zh:continue
   lam=zh/6-tl
   J=g=F(0);bad=False
   for _ in range(5):
    zs=max(zs,J)
    if zs>zh:bad=True;break
    m=min(Q('1.775'),root(zh-J));w=AHI*m
    zA=min(max(9*th,zs),zh)
    A=18*N+18*th*zA-zA*zA
    Y=min([qcap-zs*zs]+[(A-(162-k)*max(g,gl)-(k-w)*g)/(1-81*TA/(4*k)) for k in ks if k>=w])
    if Y<0:bad=True;break
    j1,g1=pair(F(ceil(lam*100),100),F(ceil(8*Y),8))
    J,g=max(J,j1),max(g,g1)
   if bad:continue
   n+=1
   for b in betas:
    kap=9*b*b-th
    assert kap>0
    emax=th+margin
    d=9-th/(b*b)
    denom=d-6*TA*(1-b*b)
    if denom<=0:continue
    vals=[]
    if Y==0:
     val=F(100)
    else:
     import math
     G2=Q('.346971')
     sigma2=max(F(0),G2-max(g,gl)**2/zh)
     # constant finite list, floating ranking only; exact verification of chosen pair.
     choices=[]
     zf,zhf,guf,glf,G2f,kapf,Yf,df,ef,taf,kkf=map(float,(zs,zh,gu,max(g,gl),G2,kap,Y,denom,emax,TA,kk))
     ths=['.25','.30','.35','.40','.45','.5','.55','.6','.65','.7','.75','.8','.85','.9','.95']
     es=['.2','.3','.35','.4','.5','.6','.75','.9','1','1.2','1.5','2','3']
     for ts in ths:
      tf=float(ts);cf=taf/(tf*df)
      for et in es:
       efeta=float(et)
       if cf*(3+efeta)>1/6:continue
       gstar=min(max((efeta+4*kkf)*zhf/2,glf),guf)
       Rf=(1-kkf)*zf-G2f/efeta-(1+4*kkf/efeta)*gstar+gstar*gstar/(efeta*zhf)
       af=(1-tf)*kapf/Yf
       bf=6/zhf+36*cf*Rf/(zhf*zhf if Rf>=0 else zf*zf)
       Cf=1+6*cf
       if af*zf*zf >= (36*af+bf)*ef*ef:
        guess=af*(zf-6*ef)**2/ef+bf*ef-Cf
       else:
        guess=2*zf*math.sqrt(af*(36*af+bf))-12*af*zf-Cf
       Df=float(6*(ell-margin))
       guess2=(af*Df*Df/ef+bf*ef if af*Df*Df>=bf*ef*ef else 2*Df*math.sqrt(af*bf))-Cf
       choices.append((max(guess,guess2),ts,et))
     val=F(-100)
     for _,ts,et in sorted(choices,reverse=True)[:4]:
      theta,eta=Q(ts),Q(et)
      c=TA/(theta*denom)
      if c*(3+eta)>F(1,6):continue
      gstar=min(max((eta+4*kk)*zh/2,max(g,gl)),gu)
      Rlo=(1-kk)*zs-G2/eta-(1+4*kk/eta)*gstar+gstar*gstar/(eta*zh)
      A=(1-theta)*kap/Y
      B=6/zh+36*c*Rlo/(zh*zh if Rlo>=0 else zs*zs)
      C=1+6*c
      if A*zs*zs >= (36*A+B)*emax*emax:
       low=A*(zs-6*emax)**2/emax+B*emax
      else:
       sqrtlo=root(A*(36*A+B))-F(1,SCALE)
       low=2*zs*sqrtlo-12*A*zs
      D0=6*(ell-margin)
      low2=A*D0*D0/emax+B*emax if A*D0*D0>=B*emax*emax else 2*D0*(root(A*B)-F(1,SCALE))
      # zlo-6e may negative only if zlo<6emax; use old bound only when nonnegative throughout.
      val=max(val,max(low,low2)-C if zs>=6*emax else low2-C)
    if val<best[b]:best[b]=val;arg[b]=[float(x) for x in (zs,zh,tl,th,Y,J,g)]
 return [dict(beta=float(b),margin=float(best[b]),exact=str(best[b]),worst=arg[b],boxes=n) for b in betas]
if __name__=='__main__':
 import sys
 t,ell,margin,kmax=map(Q,sys.argv[1:5]);out=cert(t,ell,[Q(x) for x in sys.argv[5:]],margin,kmax)
 print(json.dumps(out,indent=2))




