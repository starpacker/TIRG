"""Independent exact orbit moments and tiny-mode Wick pairing audit of cubic partition term."""
from reference_even_partition import *
from functools import cache
from itertools import combinations_with_replacement
from math import factorial as fac
from collections import Counter,defaultdict
Qmass=Wmass=F()
for W,size in fh.reps():
 if len(W)==2:
  coef=a[W[0]]*fac(2)
  for n in Counter(W).values():coef/=fac(n)
  Qmass+=size*coef*coef*__import__('functools').reduce(lambda x,y:x*y,[F(fac(n))for n in Counter(W).values()],F(1))/__import__('functools').reduce(lambda x,y:x*y,[q[k]for k in W],F(1))
 elif len(W)==4:
  coef=F(fac(4))
  for n in Counter(W).values():coef/=fac(n)
  Wmass+=size*coef*coef*__import__('functools').reduce(lambda x,y:x*y,[F(fac(n))for n in Counter(W).values()],F(1))/__import__('functools').reduce(lambda x,y:x*y,[q[k]for k in W],F(1))
assert Qmass==Q2 and Wmass==W2
print('PASS full original orbit Q²/W4² exact equality',flush=True)
# independent Wick matching in tiny complex Fourier system; disallow matches within a Wick vertex.
V=(-1,0,1);vv={-1:F(2,5),0:F(3,4),1:F(2,5)};aa={-1:F(-1,7),0:F(2,9),1:F(-1,7)}
Qp={W:F(fac(2),__import__('math').prod(fac(n)for n in Counter(W).values()))*aa[W[0]]for W in combinations_with_replacement(V,2)if not sum(W)}
Wp={W:F(fac(4),__import__('math').prod(fac(n)for n in Counter(W).values()))for W in combinations_with_replacement(V,4)if not sum(W)}
@cache
def pair(L):
 if not L:return F(1)
 i,k=L[0];z=F()
 for j,(tag,l) in enumerate(L[1:],1):
  if tag!=i and k+l==0:z+=vv[k]*pair(L[1:j]+L[j+1:])
 return z
def wick3(*polys):
 return sum(a*b*c*pair(tuple(sorted([(i,k)for i,W in enumerate((I,J,K))for k in W])))for I,a in polys[0].items()for J,b in polys[1].items()for K,c in polys[2].items())
C2s=defaultdict(F);DCs=defaultdict(F)
for i in V:
 for j in V:C2s[i+j]+=vv[i]*vv[j];DCs[i+j]+=aa[i]*vv[i]**2*vv[j]
formula=[8*sum((aa[k]*vv[k])**3 for k in V),24*sum(aa[k]*vv[k]**2 for k in V)**2,192*sum(C2s[p]*DCs[p]for p in C2s),1728*sum(z**3 for z in C2s.values())]
actual=[wick3(Qp,Qp,Qp),wick3(Qp,Qp,Wp),wick3(Qp,Wp,Wp),wick3(Wp,Wp,Wp)]
assert actual==formula
print('PASS independent all four exact Wick triple-pairing formulas',flush=True)
