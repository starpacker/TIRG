"""Exact PSD via symmetric integer fixed-point Schur lower bounds, no BLAS needed for proof."""
from itertools import product
from fractions import Fraction as Q
import numpy as np
from collections import Counter
K=[x for x in product(range(-9,10,3),repeat=3) if 0<sum(z*z for z in x)<=81]
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def t(x):return dot(x,x)
orbits=Counter(tuple(sorted(map(abs,add(x,y)))) for x in K for y in K)
def test(A):
 n=len(A)
 # floor each off-diagonal update, subtract block size from each diagonal
 # to dominate rounding by Gershgorin. Entries initially integers times 2^40.
 for k in range(n):
  p=A[k][k]
  assert p>0
  for i in range(k+1,n):
   b=A[k][i]
   for j in range(i,n):A[i][j]-=(b*A[k][j])//p
   A[i][i]-=n
def blocks(d,weighted):
 pairs=[(x,sub(d,x)) for x in K if sub(d,x) in K]
 A=[];D=[]
 for i,(x,y) in enumerate(pairs):
  w=30*(1+t(x))-225 if weighted else t(x)
  D.append(w*t(y))
  row=[]
  for j,(u,v) in enumerate(pairs):
   m=dot(x,y)*dot(u,v)*(t(d)<=81)
   r=dot(x,v)*dot(u,y)*(t(sub(x,v))<=81)
   row.append(11*r-m)
  A.append(row)
 return A,D
def certify(weighted):
 # C=.66 or 15; A gives 10 times numerator
 c=66 if weighted else 1500
 worst=-1;cnt=0
 for d,mul in sorted(orbits.items()):
  A,D=blocks(d,weighted);n=len(A)
  assert n>0 and mul%n==0
  assert np.array_equal(A,np.array(A).T)
  cnt+=mul
  test([[(c*D[i]*(i==j)-10*A[i][j])<<40 for j in range(n)] for i in range(n)])
  # diagnostic eigensolve
  w=np.sqrt(D)
  val=np.linalg.eigvalsh(np.asarray(A)/10/np.outer(w,w))[-1]
  if val>worst:worst=val;arg=d
 assert cnt==122**2
 print('weighted',weighted,'blocks',len(orbits),'pairs',cnt,'diagnostic max',worst,arg,'proved',c/100)
if __name__=='__main__':
 assert len(K)==122 and sum(map(t,K))==6372
 V=2*sum(Q(dot(x,y)**2,(1+t(x))*(1+t(y))) for x in K for y in K if t(add(x,y))<=81)
 print('conditional variance',float(V));assert V<4858
 for f in [True,False]:certify(f)
