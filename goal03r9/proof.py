"""Exact Wick expansion of an energy counterexample, no sparse input matrices."""
from pathlib import Path
import numpy as np
import sys
from fractions import Fraction as F
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial,prod,perm,comb
here=Path(__file__).resolve().parent
dot=lambda i,j:sum(x*y for x,y in zip(i,j))
P=[p for p in product(range(-3,4),repeat=3) if dot(p,p)<=9]
assert len(P)==123 and P[61]==(0,0,0)
H={k:i for i,k in enumerate(P)}
q0=F('2.670105867352688')
K=[9*dot(i,i) for i in P];q=[q0+k for k in K]
linear=q0-1-sum(1/i for i in q)/2
drive=sum(k/z for k,z in zip(K,q))/50
actions=[[H[tuple(v[j]*s for j,s in zip(order,sign))] for v in P]
         for order in permutations(range(3)) for sign in product((-1,1),repeat=3)]
def orbit(p):return set(tuple(sorted(a[j] for j in p)) for a in actions)
def mult(p):return prod(factorial(n) for n in Counter(p).values())
massless='--massless' in sys.argv
d=np.load(here/('massless.npz' if massless else 'witness.npz'))
C=defaultdict(dict);norm={};reps={}
for v,n,y in zip(d['pts'],d['power'],d['coef']):
 p=tuple(int(i) for i in v if i>=0)
 if p not in norm:
  assert sum(abs(sum(P[i][j] for i in p)) for j in range(3))==0
  orb=orbit(p)
  assert all(t not in reps for t in orb)
  for t in orb:reps[t]=p
  norm[p]=F(mult(p),len(orb))/prod(q[i] for i in p)
 assert int(n) not in C[p]
 C[p][int(n)]=F(float(y))
@lru_cache(None)
def options(h,n):
 if n==0:return [((),1)] if h==(0,0,0) else []
 if n==1:return [((H[h],),1)] if h in H else []
 out=[]
 for i,p in enumerate(P):
  for z,c in options(tuple(x-y for x,y in zip(h,p)),n-1):
   if z[0]>=i:
    s=(i,)+z
    out.append((s,factorial(n)//mult(s)))
 return out
@lru_cache(None)
def hz(n):return factorial(n)/q0**n
def row(p):
 out=defaultdict(F)
 for j,i in enumerate(p+(61,)):
  diff=int(i==61)
  rem=p if diff else p[:j]+p[j+1:]
  if diff:out[p,1,0]+=drive
  for degree in (1,2,3):
   for count in range(min(len(rem),degree)+1):
    if len(rem)+degree-2*count>4 and 61 not in (i,) and degree==1:continue
    for sub in combinations(range(len(rem)),count):
     fixed=tuple(122-rem[r] for r in sub)
     rest=tuple(x for k,x in enumerate(rem) if k not in sub)
     h=tuple(P[i][k]-sum(P[x][k] for x in fixed) for k in range(3))
     factor=F(perm(degree,count))/prod(q[x] for x in fixed)
     for z,f in options(h,degree-count):
      power=z.count(61)
      if len(rest)+len(z)-power>4:continue
      t=reps.get(tuple(sorted(rest+tuple(x for x in z if x!=61))))
      if t is None:continue
      if degree==1:a=linear
      elif degree==2:
       b,c=fixed+z
       a=F(-9*dot(P[b],P[c]),50)
      else:a=-F(1,6)
      out[t,diff,power]+=factor*f*a
 return out
def audit():
 M=D=N=L=F()
 for p,A in C.items():
  for l,x in A.items():
   w=x*x*norm[p]*hz(l)
   M+=w;D+=w*(l*q0+sum(q[i] for i in p));N+=w*(l+len(p))
  for (t,diff,r),a in row(p).items():
   if not a:continue
   sub=F()
   for n,x in A.items():
    if n<diff:continue
    j=n-diff
    for b in range(min(r,j)+1):
     l=j+r-2*b
     if l in C[t]:
      sub+=x*C[t][l]*hz(l)*perm(n,diff)*comb(j,b)*perm(r,b)/q0**b
   L+=norm[t]*a*sub
 L-=D
 print('polynomial support',sum(map(len,C.values())),len(C),flush=True)
 print('mass, D, N, L normalized',float(M),float(D/M),float(N/M),float(L/M),flush=True)
 if massless:
  assert not C.get((),{}).get(0,0)
  assert L>F('.11')*M
  print('zero mean counterexample passed')
  return
 assert D>12*M and N>F('3.20')*M and L>F('.03')*M
 assert sum(F('3.20')**k/factorial(k) for k in range(15))>F('24.53')
 print('exact signs passed')
if __name__=='__main__':audit()
