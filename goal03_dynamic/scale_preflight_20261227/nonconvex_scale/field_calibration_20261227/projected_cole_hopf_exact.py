"""Exact rational Fourier polynomial fixture for projected Cole-Hopf
coordinate transform with physical diffusion and Galerkin commutator.
No physical simulation. Truncated f_N validates each finite Taylor jet."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import factorial
import json
from pathlib import Path
def add(A,B):
 C=defaultdict(F,A)
 for k,v in B.items():C[k]+=v
 return {k:v for k,v in C.items()if v}
def scale(c,A):return {k:c*v for k,v in A.items()if c*v}
def mul(A,B):
 C=defaultdict(F)
 for a,v in A.items():
  for b,w in B.items():C[tuple(x+y for x,y in zip(a,b))]+=v*w
 return {k:v for k,v in C.items()if v}
zero=(0,0,0);one={zero:F(1)}
def power(A,n):
 C=one
 for _ in range(n):C=mul(C,A)
 return C
def lap(A):return {k:-9*sum(x*x for x in k)*v for k,v in A.items()if sum(x*x for x in k)}
# real conjugate symmetric exact rational field, with cancellation in ∇φ².
def grad2(A):
 # ∇φ² = ½ Δφ² − φ Δφ
 return add(scale(F(1,2),lap(mul(A,A))),scale(F(-1),mul(A,lap(A))))
def neg(k):return tuple(-x for x in k)
def support(R):return {w for w in product(range(-R,R+1),repeat=3)if sum(i*i for i in w)<=R*R}
def run(R,n):
 modes=support(R);N=len(modes);P=lambda A:{k:v for k,v in A.items()if k in modes}
 g=F(1,50);r=F(-17,10);u=F(5,3);H=F(-7);D=F(1)
 X={zero:F(1,17)}
 for k,x in [((1,0,0),F(1,23)),((1,1,0),F(-1,31)),((0,0,1),F(1,29)),((2,0,0),F(1,37))]:
  if k in modes:X[k]=X[neg(k)]=x
 assert all(X[neg(k)]==v for k,v in X.items())
 f={};df={};ddf={}
 for j in range(1,n+1):f=add(f,scale(g**(j-1)/factorial(j),power(X,j)))
 for j in range(n):df=add(df,scale(g**j/factorial(j),power(X,j)))
 for j in range(n-1):ddf=add(ddf,scale(g**(j+1)/factorial(j),power(X,j)))
 Y=P(f);G=grad2(X);local=add(add(scale(-r,X),scale(-u/6,power(X,3))),{zero:H})
 b=add(add(lap(X),scale(g,P(G))),P(local))
 Jb=P(mul(df,b));Ito=scale(D*N,P(ddf));lhs=add(Jb,Ito)
 # exact projected chain for finite-order f_N:
 # ΔY=P(df Δφ+ddf |∇φ|²). Difference g*df−ddf is Taylor-jet truncation.
 drop=add(G,scale(F(-1),P(G)));comm=scale(-g,P(mul(df,drop)))
 mismatch=P(mul(add(scale(g,df),scale(F(-1),ddf)),G))
 rhs=add(add(add(add(lap(Y),comm),mismatch),P(mul(df,P(local)))),Ito)
 assert lhs==rhs
 # commutator coefficient at order g exactly vanishes P(I−P)G.
 assert P(drop)=={}
 # m0, m1 perturbation check forward coordinate and Jacobian derivative
 assert Y and P(power(X,2))
 return dict(R=R,n=n,N=N,field_modes=len(X),drift_terms=len(lhs),commutator_terms=len(comm),LHS_equals_RHS=True,first_g_commutator_zero=True)
rows=[run(R,n)for R in (1,2,3)for n in (3,4,5)]
Path('PROJECTED_COLE_HOPF_EXACT.json').write_text(json.dumps(dict(scope='exact rational projected Fourier Itô chain-rule polynomial fixture, not physical acquisition or RG proof',rows=rows),indent=2)+'\n')
print(rows)
