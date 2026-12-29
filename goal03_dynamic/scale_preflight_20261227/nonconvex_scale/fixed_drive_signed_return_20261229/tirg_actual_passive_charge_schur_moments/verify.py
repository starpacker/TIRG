"""Exact rational source-only passive R3 Fourier Schur variance bounds."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
R=3;r=F(1);u=F(1)
ks=[k for k in product(range(-R,R+1),repeat=3) if sum(x*x for x in k)<=R*R]
a={k:F(9*sum(x*x for x in k))+r for k in ks}
conv=defaultdict(F)
for p in ks:
 for k in ks:
  q=tuple(i+j for i,j in zip(p,k));conv[q]+=1/(a[p]*a[k])
def gap(q):
 if q==(0,0,0): return 2*r # centered even
 m=max(abs(x) for x in q)
 m+=m%2 # even inversion sector
 return F(9*sum(abs(x) for x in q))+r*m
D={}
for i in ks:
 D[i]=sum((u*u/2)*conv[tuple(jk-ik for jk,ik in zip(j,i))]/(a[j]+gap(tuple(jk-ik for jk,ik in zip(j,i)))) for j in ks)
# exact interval containing selfconsistent lower/upper roots
def sumz(z,kind):
 return sum(1/(a[i]+u*z/2-(D[i] if kind=='upper' else 0)) for i in ks)
def bisect(lo,hi,kind,steps=55):
 assert all(a[i]+u*lo/2-(D[i] if kind=='upper' else 0)>0 for i in ks)
 assert sumz(lo,kind)>=lo and sumz(hi,kind)<=hi
 for _ in range(steps):
  m=(lo+hi)/2
  if sumz(m,kind)>m:lo=m
  else:hi=m
 return lo,hi
z0=sum(1/v for v in a.values())
lo,hi=bisect(F(0),z0,'lower')
if all(a[i]+u*lo/2-D[i]>0 for i in ks):
 if sumz(z0,'upper')<=z0: zu_lo,zu_hi=bisect(lo,z0,'upper')
 else:zu_hi=z0
else:zu_hi=z0
print('N',len(ks),'BL upper Z',float(z0),'Schur EZ lower',float(lo),'upper',float(zu_hi))
for i in [(0,0,0),(1,0,0),(1,1,0),(1,2,0)]:
 pL=1/(a[i]+u*zu_hi/2);pU=min(1/a[i],1/(a[i]+u*lo/2-D[i]))
 ai=F(9*sum(x*x for x in i))+F(5,2)
 # W_i = ∂_i(U-Uγ); true passive IBP variance formula
 wL=ai*ai*pL-ai+(r-F(5,2)+u*lo/2)
 wU=ai*ai*pU-ai+(r-F(5,2)+u*zu_hi/2)
 print(i,'Delta upper',float(D[i]),'P interval',float(pL),float(pU),'true W_i L2 squared cap',float(wU), 'lower',max(0.,float(wL)))
import json
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
def out(q, places=15, up=False):
 with localcontext() as ctx:
  ctx.prec=100
  return str((Decimal(q.numerator)/Decimal(q.denominator)).quantize(Decimal(1).scaleb(-places),rounding=ROUND_CEILING if up else ROUND_FLOOR))
rows={}
first_sum=F(0)
for k in [(0,0,0),(1,0,0),(1,1,0),(1,2,0)]:
 pl=1/(a[k]+u*zu_hi/2); pu=min(1/a[k],1/(a[k]+u*lo/2-D[k]))
 comp=a[k]+F(3,2)
 first=1-comp*pl
 rows[str(k)]={'delta_upper':out(D[k],up=True),'P_lower':out(pl),'P_upper':out(pu,up=True),'comparator_1_minus_rate_P_upper':out(first,up=True)}
 if k!=(0,0,0):first_sum+=first*(2 if k==(1,1,0) else 1)
ledger={'EZ_lower':out(lo),'EZ_upper':out(zu_hi,up=True),'rows':rows,'sum_closure_first_upper':out(first_sum,up=True)}
print(json.dumps(ledger,indent=2))
open('LEDGER.json','w').write(json.dumps(ledger,indent=2)+'\n')
