"""Exact finite rational tensor symmetrization identity check."""
from fractions import Fraction as F
from itertools import product,permutations
from math import factorial,comb
import json
from pathlib import Path
f=(F(1),F(-2));vv=sum(x*x for x in f);count=0
def arr(n):return {i:F((sum(i)+1)**2+(-1)**sum(i)) for i in product(range(2),repeat=n)}
def contract(g,d,r):
 return {u:sum((g[u+v]*__import__('functools').reduce(lambda a,i:a*f[i],v,F(1))for v in product(range(2),repeat=r)),F(0))for u in product(range(2),repeat=d-r)}
def norm(g):return sum(x*x for x in g.values())
def symprod(g,a,b):
 D={}
 for t in product(range(2),repeat=a+b):
  inds=list(__import__('itertools').combinations(range(a+b),a));z=F(0)
  for p in inds:
   q=set(p);u=tuple(t[i]for i in range(a+b)if i not in q)
   z+=g[u]*__import__('functools').reduce(lambda a,i:a*f[t[i]],p,F(1))
  D[t]=z/len(inds)
 return D
for k in range(1,4):
 for d in range(0,5):
  for r in range(min(k,d)+1):
   a,b=k-r,d-r;g=contract(arr(d),d,r);left=norm(symprod(g,a,b))*comb(a+b,a)
   right=sum((comb(a,j)*comb(b,j)*vv**(a-j)*norm(contract(g,b,j))for j in range(min(a,b)+1)),F(0))
   assert left==right,(k,d,r,left,right)
   count+=1
out=dict(exact_tensor_symmetrization_checks=count,passed=True,scope='2-dimensional integer/rational symmetric tensors; no simulation')
print(out);(Path(__file__).parent/'TENSOR_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
