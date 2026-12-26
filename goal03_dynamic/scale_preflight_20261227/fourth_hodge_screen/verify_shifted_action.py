"""Independent integer calibration of shifted block and marginal convolution bounds."""
import itertools as it,random
from collections import defaultdict
from fractions import Fraction as F
from math import comb
rng=random.Random(76129);V=range(-2,3);tests=0
for d,e in [(1,1),(2,1),(1,3),(2,2),(3,3)]:
 for a in range(min(d,e)+1):
  for trial in range(5):
   T={};G={}
   for w in it.combinations_with_replacement(V,d):
    for j in V:
     i=j+sum(w)
     if i in V:
      v=rng.randrange(-3,4)
      for x in set(it.permutations(w)):T[i,j,x]=v
   for w in it.combinations_with_replacement(V,e):
    j=sum(w)
    if j in V:
     v=rng.randrange(-3,4)
     for x in set(it.permutations(w)):G[j,x]=v
   pT=defaultdict(int);pG=defaultdict(int)
   for (i,j,x),v in T.items():pT[j+sum(x[-a:] if a else ())]+=v*v
   for (j,x),v in G.items():pG[sum(x[:e-a])]+=v*v
   m=sum(v*pG[p]for p,v in pT.items())
   A={}
   for x in it.product(V,repeat=d-a):
    for z in it.product(V,repeat=e-a):
     i=sum(x)+sum(z)
     if i not in V:continue
     value=0
     for y in it.product(V,repeat=a):
      j=sum(z)-sum(y)
      value+=T.get((i,j,x+y),0)*G.get((j,z+tuple(-q for q in y)),0)
     A[i,x,z]=value
   assert sum(v*v for v in A.values())<=m
   for b in range(d-a+1):
    for c in range(e-a+1):
     Bt=defaultdict(int);Bg=defaultdict(int);Br=defaultdict(int)
     for (i,j,x),v in T.items():Bt[sum(x[:b])]+=v*v
     for (j,x),v in G.items():Bg[sum(x[:c])]+=v*v
     for (i,x,z),v in A.items():Br[sum(x[:b])+sum(z[:c])]+=v*v
     for p,v in Br.items():
      assert v<=sum(q*Bg[p-u] for u,q in Bt.items())
     # direct sym result with first l indices selected, compare to subset-average bound
   k=d+e-2*a
   if k<=5:
    sym={}
    for W in it.combinations_with_replacement(V,k):
     i=sum(W)
     if i not in V:continue
     vals=set(it.permutations(W));v=sum(A.get((i,x[:d-a],x[d-a:]),0)for x in vals)
     for x in vals:sym[i,x]=F(v,len(vals))
    for l in range(k+1):
     obs=defaultdict(F)
     for (i,x),v in sym.items():obs[sum(x[:l])]+=v*v
     for p,v in obs.items():
      bound=F()
      for b in range(max(0,l-(e-a)),min(l,d-a)+1):
       c=l-b;Bt=defaultdict(int);Bg=defaultdict(int)
       for (i,j,x),q in T.items():Bt[sum(x[:b])]+=q*q
       for (j,x),q in G.items():Bg[sum(x[:c])]+=q*q
       bound+=F(comb(d-a,b)*comb(e-a,c),comb(k,l))*sum(q*Bg[p-u]for u,q in Bt.items())
      assert v<=bound
   tests+=1
print('PASS',tests,'integer coefficient tests; momentum block / subset convolution / symmetrization')
