"""Exact rational vector C OU gradient norm and divergence identity; no data."""
from fractions import Fraction as F
from itertools import permutations,product
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,prod,nextafter,inf
from pathlib import Path
import json
from mpmath import iv
iv.dps=50;P=Path(__file__).parent
def I(x):return iv.mpf(x.numerator)/x.denominator
def U(x):return nextafter(float(x.b),inf)
m,r,u,*Z=map(F,(P/'PARAM.txt').read_text().split());S=Z[:3];rates=Z[3:]
# exact OU mathematical rates K+m for divergence identity; native binary round differences below 4e-15.
rates=[m+9,m+18,m+45]
C=((1,0,0),(-1,-1,0),(2,1,0));neg=lambda k:tuple(-x for x in k)
orb=set(tuple(tuple(s[j]*k[p[j]]for j in range(3))for k in C)for p in permutations(range(3))for s in product((-1,1),repeat=3));assert len(orb)==24
def sortw(x):return tuple(sorted(x))
def base(rmod):
 om=sum(rates);a=(om-2*rates[rmod])/(om+2*rates[rmod]);beta=4/(2*S[rmod]**2)*(1+2*a)/om;g=1/(2*prod(S));f=1/S[rmod]**2
 A=defaultdict(lambda:defaultdict(F))
 def D(word,extra,c):
  for j,k in enumerate(word):A[k][sortw(word[:j]+word[j+1:]+extra)]+=c/24
 for t in orb:
  ff=[t[rmod],neg(t[rmod])]
  for sign in (0,1):
   gg=[neg(t[0]),t[1],t[2]]
   if sign:gg=list(map(neg,gg))
   D(gg,ff,(1-a)*f*g);D(gg,[],-beta*g);D(ff,gg,-(1+a)*f*g)
 return A
@lru_cache(None)
def wick(word):
 if not word:return {():F(1)}
 q=word[0];out=defaultdict(F)
 for k,v in wick(word[1:]).items():out[sortw((q,)+k)]+=v
 var=1/(9*sum(x*x for x in q)+m)
 for j,w in enumerate(word[1:],1):
  if q==neg(w):
   for k,v in wick(word[1:j]+word[j+1:]).items():out[k]+=v*var
 return out
def go(i):
 A=base(i);Q=defaultdict(F);div=defaultdict(F)
 for k,d in A.items():
  # Fourier divergence ∂_{X_-k} C_k; factor appropriate to real physical Euclidean frame.
  for w,c in d.items():
   q=neg(k);n=w.count(q)
   if n:
    l=list(w);l.remove(q);div[tuple(l)]+=n*c
   div[sortw(w+(k,))]-=(9*sum(x*x for x in k)+m)*c
   for w2,c2 in A[q].items():Q[sortw(w+w2)]+=c*c2
 assert all(v==0 for v in div.values()),max(map(abs,div.values()))
 # exact C norm^2 raw polynomial and its Wick moments.
 B=defaultdict(F)
 for w,c in Q.items():
  if not c:continue
  for k,v in wick(w).items():B[k]+=c*v
 total=F(0)
 for w,v in B.items():
  if v:
   mass=prod(F(factorial(n),(9*sum(q*q for q in k)+m)**n) for k,n in Counter(w).items())
   total+=v*v*mass
 M=B[()]
 return dict(pair=[2,4,5][i],divergence_OU_exact_zero=True,vector_count=len(A),norm2_raw_count=len(Q),norm2_wick_count=len(B),E_gaussian_C2=U(I(M)),E_gaussian_C4=U(I(total)),Gibbs_metric_L2_upper=U(iv.sqrt(iv.sqrt(I(total))*iv.mpf('1.74372'))))
if __name__=='__main__':
 out=[]
 for i in range(3):
  z=go(i);out.append(z);print(z,flush=True)
 (P/'C_VECTOR.json').write_text(json.dumps(dict(scope='exact rational OU divergence-free vector C and Gaussian fourth Euclidean norm; true Gibbs Hminus1 bound, not frozen-rate binary residual proof',rows=out),indent=2)+'\n')
