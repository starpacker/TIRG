"""A centered second density trial and residual. Only rational guards are used."""
import sys,json
from pathlib import Path
from math import prod
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'gap'))
from score_inputs import *
def root(y,n=2):return rootup(y,n)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def neg(a):return tuple(-i for i in a)
zero=(0,0,0)
q={k:dot(k,k)+F(5,2) for k in modes}
def wt(k):return F(1,2+dot(k,k)+9*sum(map(abs,k)))
def orb(k):return tuple(sorted(map(abs,k)))
alpha=F(json.loads((base/'ledger.json').read_text())['shift_exact'])
assert F(json.loads((base/"ledger.json").read_text())["exact_shifted_score_error_sq_upper"])<F(2256,1000)**2
def c(k,l):
 r=neg(add(k,l))
 if r not in modes:return F(0)
 return 2*(dot(l,l)-dot(k,k))/(q[k]+q[l]+q[r])
p={tuple(map(tuple,k)):F(x) for k,x in json.loads((base/'trial.json').read_text())['terms']}
from collections import defaultdict
# gradient in ordinary coordinates
dp=defaultdict(lambda:defaultdict(F))
for r,v in p.items():
 for i,k in enumerate(r):
  dp[neg(k)][r[:i]+r[i+1:]]+=v
for k in modes:
 d=defaultdict(F)
 if k==zero:d[()]=-42-alpha
 for i in modes:
  j=add(k,neg(i))
  if j not in modes:continue
  y=q[i]*c(i,neg(k))
  d[tuple(sorted((i,j)))]+=-dot(i,j)-21+y
  if k==zero:d[()]-=y/q[i]
 assert all(d[r]==dp[k][r] for r in set(d)|set(dp[k]))
print("exact physical gradient passed")
# G4 of p via rank3/rank1 contractions
lin=p.get((zero,),0)
def factor(r):return prod(factorial(z)for z in Counter(r).values())
dens=defaultdict(F)
for r,v in p.items():
 if len(r)==1:continue
 for i,k in enumerate(r):
  for j in range(i):
   if k==neg(r[j]):lin+=v/q[k]
 norm=v*v*factor(r)/prod(q[k] for k in r)
 for k in r:dens[k]+=norm/3
A=sum(dens.values());D=sum(v*v for v in dens.values());lin2=lin*lin/q[zero]
print('Wick L2 squared',float(A),float(lin2))
# rank3 fourth: 3 A² + 3*(9+9)D + 36 D via tetrahedron, see proof.
C4=3*A*A+90*D
P4=root(C4,4)+root(3*lin2**2,4)
print("p4 gamma",float(P4))
# E orbit sums rounded up in the companion ledger (verified independently there).
le=json.loads((base/'ledger.json').read_text())['by_orbit']
def wick_power(ns,m):
    # || |E| ||_2m via iterating the product formula for E^{tensor m}
    y={0:F(1)}
    for _ in range(m):
        z=defaultdict(F)
        for i,v in y.items():
            for j,t in enumerate(ns):
                for r in range(min(i,2*j)+1):
                    k=i+2*j-2*r
                    z[k]+=v*comb(i,r)*comb(2*j,r)*factorial(r)*root(t*factorial(k)/F(factorial(i)*factorial(2*j)))
        y=z
    return root(sum(x*x for x in y.values()),2*m)
from functools import lru_cache
@lru_cache(None)
def EW(w,power):
 # Minkowski by Wick rank then Gaussian hypercontractivity
 n=[F(0)]*3
 for k in modes:
  z=le[str(orb(k))]['gauss_norm_sq']
  for i in [1,2]:n[i]+=w(k)*(F(str(z[i]))+F(1,10**12))
 v0=(F(-3,2)+sum(1/t for t in q.values())/2)*sum(c(i,zero)/q[i]for i in modes)
 n[0]=w(zero)*(v0+alpha)**2
 return root(rho,power)*wick_power(n,power//2)
print('E',float(EW(lambda k:1,4)),float(EW(wt,4)),float(EW(lambda k:1,6)))
esc=F(2256,1000)
# energy estimate via Holder (any m>=2)
def interp(U,m):return root(esc**(m-2)*U**2,m)
e4=F(100)
def unity(k):return 1
assert 100**4>esc**4+2*100**2*EW(unity,4)**2
for _ in range(16):
 e4=min(root(esc**4+2*(interp(e4,m)*EW(unity,2*m))**2,4)for m in range(2,9))
print('error L4',float(e4))
table={k:moments(k,8) for k in set(orb(j) for j in modes)}
def V(m):return root(sum(wt(k)*root(rho*table[orb(k)][m],m) for k in modes))
ev=min(interp(e4,m)*V(m) for m in range(2,9))
pe=root(rho,4)*P4*EW(wt,4)
print('ev,pe',float(ev),float(pe))
# The degree three + one output of M grad(p), contracted exactly.
def out(k):
    T=defaultdict(F)
    for i in modes:
        j=add(k,neg(i))
        if j not in modes:continue
        for r,v in dp[i].items():
            T[tuple(sorted((j,)+r))]+=v*c(i,neg(k))
    T1=T.get((k,),0);T3=0
    for r,v in T.items():
        if len(r)==1:continue
        T3+=v*v*factor(r)/prod(q[j]for j in r)
        for l,a in enumerate(r):
            for j in range(l):
                if a==neg(r[j]):T1+=v/q[a]
    return T1,T3
evnorm=Counter(map(orb,modes))
tv={k:out(k) for k in evnorm}
mp=root(rho*sum(wt(k)*n*tv[k][1] for k,n in evnorm.items()))
mp1=root(rho*sum(wt(k)*n*tv[k][0]**2/q[k] for k,n in evnorm.items()))
L=root(rho*sum(n*tv[k][0]**2/q[k]**2 for k,n in evnorm.items())/2)
print("M grad p rank one and three",float(mp1),float(mp))
print("linear correction norm",float(L))
print("nu trial residual",float(ev+pe+mp),"nu total",float(ev+pe+mp+root(rho)*P4**2/2+L))
assert ev+pe+mp < 577
assert ev+pe+mp+root(rho)*P4**2/2+L<1232
assert e4<23
assert e4+root(rho,4)*P4<57
assert root(sum(root(rho*table[orb(k)][2]) for k in modes))<186
print("PASS signed second trial, residual < 577, full L2 < 1232, score L4 < 57")
assert P4*root(F(11711,1000),4)+esc*root(F(9526,1000))<F(423,10)
assert e4<F(22846,1000) and ev+pe+mp<F(57611,100)
assert F(1,10)+root(F(9441,100000))*F(1,4)+root(F(9526,1000))*(esc*F(15,1000)+577*F(96,100000))<F(1999,1000)
print("PASS score-density product norm < 42.3, Peano rectangular budget")
