"""Exact ranks by proving full column independence modulo a prime."""
from itertools import product
import numpy as np
from collections import Counter
def canon(t):
 a,b,c,d=t
 return (a,b,min(c,d),max(c,d))
def reverse(t):return canon(tuple(max(t)-j for j in t))
def norm(t):return canon(tuple(j-min(t) for j in t))
shapes=sorted(set(norm(t) for t in product(range(5),repeat=4)))
odd=[t for t in shapes if t<reverse(t)]
assert len(shapes)==215 and len(odd)==106
print('stationary shapes, odd, split by number of gaps',len(shapes),len(odd),Counter(len(set(t))-1 for t in odd))
def col(t,n):
 a=sorted(set(t));key=tuple(a.index(j) for j in t)
 return {(key,b):int(np.prod([x**y for x,y in zip(np.diff(a),b)])) for b in product(range(n+1),repeat=len(a)-1) if 1<=sum(b)<=n}
def rank(A):
 p=1000003
 A=A.copy()%p
 count=0
 for j in range(A.shape[1]):
  nz=np.flatnonzero(A[count:,j])
  if len(nz):
   i=count+nz[0]
   A[[count,i]]=A[[i,count]]
   A[count]=(A[count]*pow(int(A[count,j]),-1,p))%p
   A[count+1:]=(A[count+1:]-A[count+1:,j,None]*A[count])%p
   count+=1
 return count
def rational_rank(A):
 from fractions import Fraction
 piv={}
 for row in A.tolist():
  cur={j:Fraction(t) for j,t in enumerate(row) if t}
  while cur:
   j=min(cur);x=cur[j]
   if j not in piv:
    piv[j]={k:y/x for k,y in cur.items()};break
   for k,y in piv[j].items():
    v=cur.get(k,0)-x*y
    if v:cur[k]=v
    else:cur.pop(k,None)
 return len(piv)
for n in range(1,5):
 cols=sorted(set(k for t in shapes for k in col(t,n)))
 rows=[]
 for t in odd:
  x,y=col(t,n),col(reverse(t),n)
  rows.append([x.get(k,0)-y.get(k,0) for k in cols])
 a=np.array(rows,dtype=np.int64)
 rr=rational_rank(a)
 assert rr==rank(a)
 print('order, exact rank, surviving directions',n,rr,106-rr)
 if n==3:
  assert rank(a)==101
  for t in odd:
   if max(t)==1:
    assert not np.any(sum(w*a[odd.index(tuple(h*i for i in t))] for h,w in enumerate([-4,6,-4,1],1)))
 if n==4:assert rank(a)==106
