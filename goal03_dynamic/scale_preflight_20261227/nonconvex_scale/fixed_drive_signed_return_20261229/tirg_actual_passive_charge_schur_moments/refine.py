"""Iterated true passive source Schur upper using previously certified P upper."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from decimal import Decimal,localcontext,ROUND_CEILING,ROUND_FLOOR
R=3;r=F(1);u=F(1); scale=10**16
ks=[k for k in product(range(-R,R+1),repeat=3) if sum(z*z for z in k)<=R*R]
a={k:F(9*sum(z*z for z in k))+r for k in ks}
def ceil(q): return F(-(-q.numerator*scale//q.denominator),scale)
def floor(q): return F(q.numerator*scale//q.denominator,scale)
def gap(q):
 if q==(0,0,0): return 2*r
 m=max(abs(z) for z in q);m+=m%2
 return F(9*sum(abs(z) for z in q))+r*m
def bisect(fn,lo,hi,steps=55):
 assert fn(lo)>=lo and fn(hi)<=hi
 for _ in range(steps):
  m=(lo+hi)/2
  if fn(m)>m:lo=m
  else:hi=m
 return floor(lo),ceil(hi)
zBL=sum(1/v for v in a.values())
zL,_=bisect(lambda z:sum(1/(a[i]+u*z/2) for i in ks),F(0),zBL)
PU={k:ceil(1/a[k]) for k in ks}
for n in range(5):
 conv=defaultdict(F)
 for p in ks:
  for k in ks:
   q=tuple(i+j for i,j in zip(p,k));conv[q]+=PU[p]/a[k]
 D={i:ceil(sum((u*u/2)*conv[tuple(jk-ik for jk,ik in zip(j,i))]/(a[j]+gap(tuple(jk-ik for jk,ik in zip(j,i)))) for j in ks)) for i in ks}
 f=lambda z:sum(1/(a[i]+u*z/2-D[i]) for i in ks)
 assert all(a[i]+u*zL/2-D[i]>0 for i in ks)
 _,zU=bisect(f,zL,zBL) if f(zBL)<=zBL else (None,ceil(zBL))
 PU={i:min(PU[i],ceil(1/(a[i]+u*zL/2-D[i]))) for i in ks}
 print('iter',n,'Z',float(zL),float(zU))
 s=F(0)
 for i in [(1,0,0),(1,1,0),(1,2,0)]:
  PL=floor(1/(a[i]+u*zU/2)); comp=a[i]+F(3,2)
  s+=(1-comp*PL)*(2 if i==(1,1,0) else 1)
  print(' ',i, 'P', float(PL),float(PU[i]),'D',float(D[i]), 'IBP first', float(1-comp*PL))
 print('sum first',float(s))
print('final exact first bound',s)
# Pair derivative covariance in closure IBP: W_ij=(u/2)(phi^2)_{i+j} when i+j!=0.
cov2=defaultdict(F)
for p in ks:
 for k in ks:
  q=tuple(i+j for i,j in zip(p,k));cov2[q]+=2*PU[p]/a[k]
q2=(2,2,0);e=(0,1,0)
pair=F(1,4)*(cov2[q2]+2*cov2[e])
print('refined source pair covariance caps',float(cov2[q2]),float(cov2[e]),'sum fourth-IBP pairs',float(pair),'exact cap rounded upward',ceil(pair))
