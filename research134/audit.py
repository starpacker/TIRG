"""Independent 162 audit. No layout import. Exact integer Bareiss pivots."""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations,product,combinations_with_replacement
from math import lcm
from pathlib import Path
import numpy as np

def dot(x,y):return sum(i*j for i,j in zip(x,y))
K=sorted(v for v in product(range(-3,4),repeat=3) if dot(v,v)<=9)
def add(x,y):return tuple(i+j for i,j in zip(x,y))
pairs=defaultdict(list)
for x,y in combinations_with_replacement(K,2):
 if any(x) or any(y):pairs[add(x,y)].append((x,y))
actions=[]
for perm in permutations(range(3)):
 for sig in product([-1,1],repeat=3):
  actions.append({v:tuple(s*v[i] for s,i in zip(sig,perm)) for v in K})
neg={v:tuple(-i for i in v) for v in K}
def label(x,y,u,v):
 return min(tuple(sorted((a[x],a[y],a[neg[u]],a[neg[v]]))) for a in actions)
blocks=[]
data=iter(map(int,np.load(Path(__file__).with_name('candidate162.npz'))['Z']))
seen=set()
diff=defaultdict(int)
wt=defaultdict(int)
for d in sorted(pairs):
 if d in seen:continue
 orbit={tuple(s*i for s,i in zip(sig,p)) for sig in product([-1,1],repeat=3) for p in permutations(d)}
 seen.update(orbit)
 d=min(v for v in orbit if min(v)>=0)
 blocks.append(d)
assert seen==set(pairs)
values=[]
for d in sorted(blocks):
 orbit={tuple(s*i for s,i in zip(sig,p)) for sig in product([-1,1],repeat=3) for p in permutations(d)}
 a=[]
 for x,y in pairs[d]:
  row=[]
  for u,v in pairs[d]:
   key=label(x,y,u,v)
   m=(2-(x==y))*(2-(u==v))
   z=next(data)
   ref=45000000*dot(d,d)-10000000*(d in K)*dot(x,y)*dot(u,v)
   diff[key]+=len(orbit)*m*(ref-z)
   if z:wt[key]+=len(orbit)*m
   row.append((key,m,z))
  a.append(row)
 values.append(a)
assert next(data,None) is None
assert all(not diff[k] or wt[k] for k in diff)
rank=nullity=0
for block in values:
 A=[[m*(z+Fraction(diff[k],wt[k])) if z else 0 for k,m,z in row] for row in block]
 assert A==[list(row) for row in zip(*A)]
 idx=[i for i,r in enumerate(A) if any(r)]
 nullity+=len(A)-len(idx)
 rank+=len(idx)
 d=lcm(*(v.denominator for row in A for v in row))
 M=[[int(d*A[i][j]) for j in idx] for i in idx]
 prev=1
 for k in range(len(M)):
  piv=M[k][k]
  assert piv>0
  for i in range(k+1,len(M)):
   for j in range(i,len(M)):
    M[i][j],rem=divmod(piv*M[i][j]-M[k][i]*M[k][j],prev)
    assert not rem
  prev=piv
print('independent direct group and exact Bareiss',len(blocks),len(diff),rank,nullity)
