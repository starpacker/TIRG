"""Exact polynomial curl and stationary small-lag budget. No empirical inputs."""
from fractions import Fraction as F
from itertools import product,permutations
from collections import defaultdict
from math import factorial
from mpmath import iv
iv.dps=42
R=iv.mpf
def sq(k):return 9*sum(i*i for i in k)
def neg(k):return tuple(-j for j in k)
def minus(i,j):return tuple(a-b for a,b in zip(i,j))
S={p for p in product(range(-3,4),repeat=3) if sq(p)<=81}
a,b,c,d=(1,0,0),(1,1,0),(1,2,0),(-2,-1,0)
# Canonicalize by lengths for pairs; verify the only three-leg orbits explicitly.
def orbit(p):
 return min(tuple(sorted(tuple(x[j]*r for j,r in zip(order,sign)) for x in p))
            for order in permutations(range(3)) for sign in product((-1,1),repeat=3))
def add(x,y):return tuple(i+j for i,j in zip(x,y))
def curl(U,V):
 # compute 2[Gamma(U,LV)-Gamma(V,LU)] by raw differentiation of projected drift
 out=defaultdict(F)
 for A,B,sign in [(U,V,2),(V,U,-2)]:
  for i,x in enumerate(A):
   for j,y in enumerate(B):
    assert x!=neg(y)
    z=add(x,y);other=A[:i]+A[i+1:]+B[:j]+B[j+1:]
    if z in S:
     out[tuple(sorted(other+(z,)))]+=sign*2*9*sum(r*s for r,s in zip(x,z))*F(1,50)
    for r in S:
     s=minus(z,r)
     if s in S:out[tuple(sorted(other+(r,s)))]+=-F(sign,2)
 ans=defaultdict(F)
 for p,u in out.items():
  if u:ans[orbit(p)]+=u
 return ans
A=curl((a,c),(neg(b),neg(b)))
H=curl((a,neg(a)),(b,neg(b)))
B=curl((a,),(b,d))
tb=orbit((a,b,d));tp=orbit((a,minus(b,a),neg(b)))
assert A=={tb:-F(36,25),tp:F(108,25)}
assert H=={tb:-F(36,25),tp:-F(36,25)}
assert B=={orbit((d,neg(d))):-F(18,25),orbit((b,neg(b))):-F(72,25)}
print('A,power,B',dict(A),dict(H),dict(B))
# I_i <= w_i+sqrt(V_i I_i); 202 gives E||X||² < 11 directly
def lower(k,n):
 w=1+sq(k)+R(11)/2
 s=R('1.631')/n
 return 4/(iv.sqrt(s)+iv.sqrt(s+4*w))**2
C=R('.72')*lower(d,24)+R('2.88')*lower(b,12)
print('B curvature magnitude lower',C)
assert C>R('.12259')
# homogenized l1 bound for exact L^k on a raw coordinate product. Norm 2 for X in space.
def norms(deg):
 d={deg:F(1)}
 for power in range(6):
  yield sum(R(x.numerator)/x.denominator*iv.sqrt(moment(j)) for j,x in d.items())
  nd=defaultdict(F)
  for j,x in d.items():
   if j>1:nd[j-2]+=j*(j-1)*x
   if j:
    nd[j]+=82*j*x
    nd[j+1]+=F(81*123,50)*j*x
    nd[j+2]+=F(123**2,6)*j*x
  d=nd
def moment(n):
 if n==0:return 1
 if n==1:return 11
 return 8*(123+2*(n-2))*moment(n-2)
one=list(norms(1));two=list(norms(2))
for k,weights in [(3,[-2,1]),(5,[F(-104,12),F(114,12),F(-56,12),F(11,12)])]:
 for p in range(1,k):
  assert sum(w*i**p for i,w in enumerate(weights,1))==(2 if p==2 else 0)
 M=one[k]*two[0]+two[k]*one[0]
 factor=sum(abs(w)*i**k for i,w in enumerate(weights,1))/F(factorial(k))
 scale=M*factor.numerator/factor.denominator
 h=(C/(2*scale))**(R(1)/(k-2))
 print('order',k,'M',float(M.b),'half-signal spacing',float(h.a),'error budget at frozen spacing',float((scale*R('.004')**(k-2)).b))
 if k==5:
  assert h>R('1e-11')
  # Bound the second moment of the five-frame contrast. Each lag is
  # averaged over all eligible pairs to enforce antisymmetry of the movie.
  from pathlib import Path
  import numpy as np
  assert max(np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')['var'])<.001
  wsum=sum(map(abs,weights))
  second=4*(R(wsum.numerator)/wsum.denominator)**2*32*(moment(3)+6*R('.001')**3)
  lower=2*R('.06')**2/second
  print('second moment upper and KL/h^4 lower at h <= 1e-11',second,lower)
  assert lower>R('8e-12')
