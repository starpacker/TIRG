"""Integer Fourier trace audit. No Monte Carlo."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from collections import defaultdict
import numpy as np
def up(x,d=10**28):
 return Q(isqrt(int(x*d*d))+1,d)
def energy():
 K=np.array([a for a in product(range(-3,4),repeat=3) if sum(x*x for x in a)<=9],dtype=np.int64)
 assert len(K)==123
 q=1+9*np.sum(K*K,axis=1)
 U=sum(Q(1,int(x)) for x in q)
 W=sum(1/(int(x)+U/2) for x in q)
 c=W**2/(2*W+3*U**2)
 V=[1-c/int(x) for x in q]
 M=sum(Q(int(x-1),int(x))*v for x,v in zip(q,V))
 B=9*K@K.T
 B[np.sum((K[:,None,:]+K[None,:,:])**2,axis=2)>9]=0
 T=[sum(Q(int(bij)**2,int(x*y))*v for bij,y,v in zip(row,q,V)) for row,x in zip(B,q)]
 H=sum((4*M*Q(int(x-1),int(x))+8*y)**2 for x,y in zip(q,T))
 mu=(M*M+2*sum(T))/10**7
 # ordered a,b,c,d with a+b+c+d=0 via lookup at -a-b-c
 ix=K@np.array([361,19,1])
 grid=np.full(19**3,-1,dtype=np.int64)
 grid[ix+3429]=np.arange(123)
 group=defaultdict(int);slices=[]
 for a in range(123):
  d=grid[3429-ix[a]-ix[:,None]-ix[None,:]]
  b,k=np.where(d>=0);d=d[b,k]
  p=8*(B[a,b]*B[k,d]+B[a,k]*B[b,d]+B[a,d]*B[b,k])
  denom=q[a]*q[b]*q[k]*q[d]
  slices.append(sum(Q(num,bot) for num,bot in zip((p*p).tolist(),denom.tolist())))
  for num,bot in zip((p*p).tolist(),denom.tolist()):group[bot]+=num
 tensor=sum(Q(x,b) for b,x in group.items())
 assert sum(slices)==tensor
 t=tensor/10**14
 h=max(4*M*Q(int(x-1),int(x))+8*y for x,y in zip(q,T))/10**7
 def step(e,b):return b+up(b*b+e*e)
 z3=up(t*t+2*sum((l/10**14)**2 for l in slices))
 z2=step(t/2,z3)
 hh=(h+up(z2))**2
 z1=step((H+tensor/6)/10**14,hh)
 z0=step((H+tensor/6)/2/10**14,z1)
 print('op H, third, second, HH, first, centered fourth root',*[float(z) for z in [h,z3,z2,hh,z1,z0]])
 var=(H+tensor/6)/2/10**14
 print('U W c M sumT H tensor mu var',*[float(x) for x in (U,W,c,M,sum(T),H,tensor,mu,var)])
 return mu,var,z0
def rec(m,v):
 y=Q(0)
 for j in range(64):
  x=2*j*m
  assert y>=3*x*x and v<2*m*m
  y+=12*(m*x+up(v*(y-x*x))+m*m+v)
 x=128*m
 return x,y
if __name__=='__main__':
 m,v,w4=energy();x,y=rec(m,v)
 import math
 h=float(x/2)-float(x*x/y)*math.log(math.cosh(math.sqrt(float(y/x))))
 print('x y diagnostic entropy, n',float(x),float(y),h,-math.log(.64)/(2*h))
