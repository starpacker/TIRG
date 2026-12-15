"""A mixed quadratic-cubic Kantorovich cost for a complete equal-time moment."""
import numpy as np
from fractions import Fraction as F
from itertools import product,permutations
r=F('2.974');b=F('.824')
points=list(product(range(-3,4),repeat=3))
K={x:9*sum(t*t for t in x) for x in points if sum(t*t for t in x)<=9}
V=sum(1/(i+r) for i in K.values())
L=[(9,45,72),(18,18,72),(9,36,45),(9,18,45),(9,9,18)]
def geometry(k):
 ids=[i for i,t in K.items() if t in k]
 v=np.array(ids)
 q=np.array([K[i] for i in ids])
 tri=[]
 for i,j in product(range(len(ids)),repeat=2):
  a=tuple(-v[i]-v[j])
  if a in ids and tuple(sorted([q[i],q[j],K[a]]))==k:
   tri.append(tuple(sorted([i,j,ids.index(a)])))
 tri=np.unique(tri,axis=0)
 return v,q,tri
def forcing(k):
 q=[i+r for i in k]
 rate=sum(q)
 val=sum(x*(F(sum(k)-2*i,50)-b) for x,i in zip(q,k))
 return val/(rate*np.prod(q))
def shape(k):
 v,q,T=geometry(k)
 def index(x):return (x+6)@np.array([169,13,1])
 w=np.array([1/(list(q).count(i)/k.count(int(i)))**.5 for i in q])
 pair=index(v[None,:,:]+v[:,None,:])
 J=index(v)
 W=np.bincount(pair.ravel(),weights=np.outer(w,w).ravel(),minlength=13**3)
 u=W@W/6
 energy=((q+float(1+(b*b+V)/2))*w*w).sum()
 drift=.01*(q*w*W[J]).sum()
 sig=np.prod(w[T],axis=1).mean()
 l=sig/(2*np.sqrt(energy*u)-drift)
 return len(T),l,np.sqrt(energy/u)
if __name__=='__main__':
 for k in L:
  n,l,s=shape(k)
  y=float(forcing(k))
  print(k,n,'baseline',y,'adversary scale',s,'necessary price scale',l,'limiting charge',-y/l)
