"""Independent rational small sphere Wick cross coefficient query audit."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,prod
from pathlib import Path
import json
P=Path(__file__).parent
@lru_cache(None)
def toy(R):
 W=[k for k in product(range(-R,R+1),repeat=3)if sum(x*x for x in k)<=R*R];M=set(W);z=(0,0,0);K={q:9*sum(x*x for x in q)for q in W};a=F(3);r=F(-2);u=F(5,3);g=F(1,20);s={q:1/(a+K[q])for q in W};V=sum(s.values());ell=a-r-u*V/2
 neg=lambda q:tuple(-x for x in q);summ=lambda *q:tuple(sum(t[i]for t in q)for i in range(3));sub=lambda p,q:summ(p,neg(q))
 A=lambda p,q,l:2*g*(K[q]-K[p])/(K[p]+K[q]+K[l]+3*a)
 @lru_cache(None)
 def wick(w):
  if not w:return {():F(1)}
  out=defaultdict(F);q=w[0]
  for k,v in wick(w[1:]).items():out[tuple(sorted((q,)+k))]+=v
  for j,k in enumerate(w[1:],1):
   if k==neg(q):
    for a0,v in wick(w[1:j]+w[j+1:]).items():out[a0]+=v*s[q]
  return out
 trip=defaultdict(list)
 for t in product(W,repeat=3):
  q=summ(*t)
  if q in M:trip[q].append(t)
 cnt=0
 for p in [(1,0,0),(1,1,0),(2,0,0)]:
  raw=defaultdict(F);T=F(0)
  for l in W:
   q=sub(p,l)
   if q not in M or l==z or q==z:continue
   c=A(p,q,l);T+=c*s[l]
   raw[tuple(sorted((q,l)))]+=c*(a-r)
   for t in trip[q]:raw[tuple(sorted(t+(l,)))]-=u/6*c
  B=defaultdict(F)
  for w,c in raw.items():
   for v,f in wick(w).items():B[v]+=c*f
  for n in [2,4]:
   for w in combinations_with_replacement(W,n):
    if summ(*w)!=p:continue
    c=F(0)
    if n==2:
     for l in set(w):
      q=sub(p,l)
      if l!=z and q!=z:c+=ell*A(p,q,l)
     c-=u/2*(1 if w[0]==w[1]else 2)*T
    else:
     for l in set(w):
      q=sub(p,l)
      if l==z or q==z or q not in M:continue
      rem=list(w);rem.remove(l);c-=u/6*A(p,q,l)*factorial(3)/prod(factorial(v)for v in Counter(rem).values())
    assert c==B[w],(p,w,c,B[w]);cnt+=1
 return cnt
if __name__=='__main__':
 n=toy(2);print(n);(P/'HIGH_CROSS_FIXTURE.json').write_text(json.dumps(dict(scope='exact rational independent R2 raw Gaussian Wick normal order vs coefficient query, not physical simulation',checks=n),indent=2)+'\n')
