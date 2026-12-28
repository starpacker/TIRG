"""Exact small rational audits for general symmetric-tensor norm and block fractions."""
from fractions import Fraction as F
from itertools import product,combinations,permutations
from math import comb,factorial
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_augmented_direction_covariance import W,K
assert len(W)==123 and all(tuple(W[i]+W[122-i])==(0,0,0)for i in range(123))
assert max(K)+1==82
def arr(n,tag):return {t:F((sum(t)+tag)**2+(-1)**sum(t))for t in product(range(2),repeat=n)}
def norm(q):return sum(x*x for x in q.values())
def contract(g,h,d,e,r):
 return {a+b:sum((g[a+j]*h[b+j]for j in product(range(2),repeat=r)),F(0))for a in product(range(2),repeat=d-r)for b in product(range(2),repeat=e-r)}
def sym(g,h,d,e):
 out={}
 for t in product(range(2),repeat=d+e):
  z=F(0)
  for p in combinations(range(d+e),d):
   S=set(p);z+=g[tuple(t[i]for i in p)]*h[tuple(t[i]for i in range(d+e)if i not in S)]
  out[t]=z/comb(d+e,d)
 return out
checks=0
for d in range(5):
 for e in range(5):
  g,h=arr(d,1),arr(e,3)
  lhs=norm(sym(g,h,d,e))*comb(d+e,d)
  rhs=sum((comb(d,r)*comb(e,r)*norm(contract(g,h,d,e,r))for r in range(min(d,e)+1)),F(0))
  assert lhs==rhs,(d,e,lhs,rhs);checks+=1
# Independent ordered-tensor selection fraction for repeated indices.
for e in range(1,5):
 for t in product(range(3),repeat=e):
  if tuple(sorted(t))!=t:continue
  orders=set(permutations(t))
  for r in range(e+1):
   a={};b={}
   for p in combinations(range(e),r):
    k=tuple(t[i]for i in p);a[k]=a.get(k,F(0))+F(1,comb(e,r))
   for p in orders:
    k=tuple(sorted(p[:r]));b[k]=b.get(k,F(0))+F(1,len(orders))
   assert a==b;checks+=1
out=dict(exact_general_sym_and_block_fraction_checks=checks,mode_inversion=True,passed=True)
print(out);Path('BLOCK_TENSOR_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
