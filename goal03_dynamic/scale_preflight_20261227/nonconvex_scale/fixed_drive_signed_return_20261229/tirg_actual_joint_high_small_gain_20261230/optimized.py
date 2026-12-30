from signed import *
from functools import lru_cache
import json
# Joint high conservative comparison: exact stationary weighted constraints.
# Covers mean of either sign and all tau in [-t,0].
def cert(t,ell,betas):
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
    # Active output included, but active tangent generation still separate.
    L=b*b/kap
    # <u,Lop*x> >= L/2*(C_all - sqrt(Y*A_all)).
    # C_all >= 18a G - 6m Lambda; use Cauchy over m, sqrt(z-m^2).
    deficit=max(F(0),root(zh*(36*lam*lam+Y))-ALO*max(g,gl))
    shift=AHI/18*L*deficit/2
    vals=[]
    for eta in map(Q,['.75','.9','1','1.1','1.2','1.3','1.4','1.5','1.75','2']):
     k=(1+eta)**2/(4*eta)
     scale=2/(1+eta)
     zl2=max(F(0),zs-scale*shift)
     ms=-th-scale*scale*TA*L*gu+zl2*zl2/(6*zs+Y/kap)
     vals.append(k*ms-(k-1)*lam)
    val=max(vals)
    if val<best[b]:best[b]=val;arg[b]=[float(x) for x in (zs,zh,tl,th,Y,J,g)]
 return [dict(beta=float(b),margin=float(best[b]),exact=str(best[b]),worst=arg[b],boxes=n) for b in betas]
if __name__=='__main__':
 out=cert(Q('.234'),Q('.095'),[Q(str(b)) for b in [.4,.45,.5,.55,.6,.65,.7,.8,1.]])
 print(json.dumps(out,indent=2))

