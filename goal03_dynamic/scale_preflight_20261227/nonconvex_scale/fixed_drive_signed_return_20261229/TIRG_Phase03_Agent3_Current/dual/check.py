from pathlib import Path
from score_inputs import *
from collections import defaultdict
from fractions import Fraction as F
def rt(x,n=2):return rootup(x,n)
def orb(k):return tuple(sorted(map(abs,k)))
def wt(k):return F(1,2+dot(k,k)+9*sum(map(abs,k)))
rho=F(9526,1000)
reps=Counter(map(orb,modes))
table={k:moments(k,6) for k in reps}
def V(m):return rt(sum(reps[k]*wt(k)*rt(rho*table[k][m],m) for k in reps))
def product(f,g):
 y=defaultdict(F)
 for i,c in f.items():
  for j,d in g.items():
   for r in range(min(i,j)+1):
    k=i+j-2*r
    y[k]+=c*d*comb(i,r)*comb(j,r)*factorial(r)*rt(F(factorial(k),factorial(i)*factorial(j)))
 return y
def n2(f):return rt(sum(x*x for x in f.values()))
def n4(f):return rt(n2(product(f,f)))
# The accepted core score residual has odd Wick ranks at most seven.
# Gaussian hypercontractivity followed by a single density transfer.
r2=F(1284,1000)
r4=rt(rho,4)*rt(3**7)*F(417,1000)
assert r4<27*r2 and r2**2<rho*F(417,1000)**2
def priced(m):
 # h=atanh(1/m); exp(2 h log(r4/r2)) upper via r4/r2<=27, log 27<3.30
 h=sum(F(1,(2*i+1)*m**(2*i+1)) for i in range(10))+F(2,m**21)
 x=h*F(66,10)
 assert x<3
 # integrate exp(6.6 t) on [0,h]
 f=1+sum(x**i/factorial(i+1) for i in range(1,25))+2*x**25/factorial(26)
 return (F(463,1000)+r2*h*f)*V(m)
assert sum(F(33,10)**i/factorial(i) for i in range(20))>27
ev=min(priced(m)for m in [3,4,5,6])
print('error * V',float(ev))
d={1:F(11,1000),3:F(289,1000),5:F(53,1000)}
import json
le=json.loads((Path(__file__).resolve().parent/'ledger.json').read_text())['by_orbit']
P={0:F(76),2:F(125),4:F(177),6:F(172)}
def pE(orbi):
 ns={j*2:rt(F(str(le[str(orbi)]['gauss_norm_sq'][j]))+F(1,10**12))for j in [1,2]}
 if orbi==(0,0,0):ns[0]=F(122,1000)
 y=product(ns,ns)
 return sum(v*y[i] for i,v in P.items())
pe=rt(rho*sum(wt(k)*n*pE(k) for k,n in reps.items() if any(k)))
print('nonzero pe',float(pe))
C=0;K=0;B=defaultdict(F)
for k in modes:
 if not any(k):continue
 v=0
 for i in modes:
  j=tuple(x-y for x,y in zip(k,i))
  if j not in modes:continue
  a=wt(k)*F((dot(i,j)+21)**2)/((dot(i,i)+F(5,2))*(dot(j,j)+F(5,2)))
  v+=a;B[i]+=a
 K=max(K,v);C+=v
B=max(B.values())
w=defaultdict(F)
for n,x in d.items():
 w[n+2]+=rt(2*C+4*n*B+n*(n-1)*K)*x
 w[n]+=2*n*rt(B)*x
 w[n-2]+=rt(n*(n-1)*K)*x
print("C K B",float(C),float(K),float(B),float(rt(rho)*n2(w)))

dv=rt(rho)*n2(w)
t=rt(F(39434,1000)**2-F(9665,1000)*F(1485,100)**2/2)
z=F(423,10)
fee=ev+rt((pe+dv+t)**2+rho*z*z/2)
total=fee+rt(rho)*F(1272,10)
print("nu residual mu",float(fee),"total",float(total),"dual",float(rt(rho)*fee),float(rt(rho)*total))
E=F(27,10)
assert rho*F(2,3)*(9/E+rt(2952)*rt((F(3,2)/E)**3))<170
assert F(28617,10**6)*(rt(rho)+rt(170))<F(463,1000)
assert ev<61 and pe<F(724,10) and dv<F(287,10)
assert fee<215 and total<608 and rt(rho)*fee<664 and rt(rho)*total<1875
