"""Independent symbolic m>0 formula for Gaussian bare physical neutral A closure.
Only finite local contractions, engineering K=9|k|²."""
import sympy as sy
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
import json
from physical_A_gaussian_static_second import W,ix,K,neg,m as m0,g as g0
m,g=sy.symbols('m g',positive=True);lam=lambda k:m+K[k];s=lambda k:1/lam(k)
a,b,c=[ix[p]for p in ((1,0,0),(1,1,0),(1,2,0))];eta=2*lam(b)/(lam(a)+lam(c)+2*lam(b))
# W0=f∇h−eta∇(fh), only degree3; no Wick contraction inside its word.
terms=[(neg(b),(a,c,neg(b)),2*(1-eta)),(a,(c,neg(b),neg(b)),-eta),(c,(a,neg(b),neg(b)),-eta)]
def cbar(t):
 S=sum(K[i]for i in t);return sy.factor(sum(lam(i)*(S-2*K[i])/2 for i in t)/sum(lam(i)for i in t))
total=0;rows=[]
for k,t,w in terms:
 # after single cross contraction of V(k) quadratic with W0 cubic, χ target degree3.
 # Iterate ordered q,l but only if contraction matches.
 for q in range(len(W)):
  l=ix.get(tuple(W[k][j]-W[q][j]for j in range(3)))
  if l is None:continue
  v=g*((K[q]+K[l]-K[k])*sy.Rational(1,2)-cbar((neg(k),q,l)))
  for a0,p in enumerate(t):
   for v0,n in enumerate((q,l)):
    if p!=neg(n):continue
    t1=tuple(sorted(t[:a0]+t[a0+1:]+((q,l)[1-v0],)))
    ct=g*cbar(tuple(neg(i)for i in t1))*2/sy.prod(sy.factorial(k0)for k0 in Counter(t1).values())
    mass=sy.prod(s(k0)**n0*sy.factorial(n0)for k0,n0 in Counter(t1).items())
    z=sy.factor(w*v*s(p)*ct*mass)
    if z!=0:total+=z;rows.append(dict(k=W[k],ql=[W[q],W[l]],contract=W[p],remaining=[W[x]for x in t1],term=str(z)))
 ans=sy.factor(total);print('TOTAL',ans);num,den=sy.fraction(ans/g**2);num=sy.factor(num);den=sy.factor(den)
 out=dict(scope='Gaussian bare closure only; m symbolic and g small; no physical samples',symbolic=str(ans),numerator=str(num),denominator=str(den),numerator_coefficients=list(map(str,sy.Poly(num,m).all_coeffs())),numeric=float(ans.subs({m:float(m0),g:float(g0)})),terms=rows)
 Path('PHYSICAL_A_GAUSSIAN_SYMBOLIC_CLOSURE.json').write_text(json.dumps(out,indent=2)+'\n');print('numeric',out['numeric'])
