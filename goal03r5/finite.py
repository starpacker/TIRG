"""Exact 48+16 passive-start counterexample to deleting the A-like mixed term."""
from fractions import Fraction as F
import itertools, numpy as np
# Six states. Hidden sign flips drive. The observed 3-state coordinate is fixed.
P=np.full((6,6),F(1,100))
np.fill_diagonal(P,F(95,100))
K=np.full((6,6),F(0))
for i in range(6):
 t=F((i%3+1)*(1 if i<3 else -1),500)
 K[i,i]+= -t
 K[i,(i//3)*3+(i+1)%3]=t
assert (P+K>0).all() and (P-K>0).all() and (K.sum(1)==0).all()
assert (np.roll(K,(3,3),axis=(0,1))==-K).all()
def series(n):
 A=np.eye(6,dtype=int).astype(object)
 B=C=0*P
 for _ in range(n):A,B,C=A@P,B@P+A@K,C@P+B@K
 return A,B,C
pi=np.full(6,F(1,6))
H=[pi@M for M in series(48)]
M=series(4)
out=np.empty((3,)*5+(3,),object)
for obs in itertools.product(range(3),repeat=5):
 e=(np.arange(6)%3==obs[0])
 r=H[0]*e
 s=t=0*r
 for k in obs[1:]:
  r,s,t=[v*(np.arange(6)%3==k) for v in [r@M[0],s@M[0]+r@M[1],t@M[0]+s@M[1]+r@M[2]]]
 assert sum(s)==0
 def weight(j,l):
  f=H[j]*e
  b=f*0
  for k in obs[1:]:
   mask=(np.arange(6)%3==k)
   f,b=(f@M[0])*mask,(f@M[1]+b@M[0])*mask
  return sum(b if l else f)
 out[obs]=sum(t),weight(1,1),weight(2,0)
a=out-out.transpose(4,3,2,1,0,5)
assert all(np.sum(a.reshape(-1,3),axis=0)==0)
i=np.unravel_index(abs(a[...,1]).argmax(),(3,)*5)
assert all(a[i])
print('word and 2nd order differences (window, cross, initial)',i,[float(t) for t in a[i]])
