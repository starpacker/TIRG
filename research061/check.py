from itertools import product
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
here=Path(__file__).resolve().parent
nodes,weights=leggauss(22)
K=np.array([[1,0],[1,2],[-1,-1],[-1,-1]])
def rule(l,h):return l+(h-l)*(nodes+1)/2,(h-l)*weights/2
def test(t):
 val=0
 for i in range(4):
  for j in range(4):
   if j==i:continue
   a,b=[r for r in range(4) if r!=i and r!=j]
   p=K[i]+K[j]
   Q=1+9*(K**2).sum(1);q=1+9*p@p
   D=lambda k,u:np.exp(-Q[k]*abs(t[k]-u))/Q[k]
   cuts=sorted({0,*t})
   for l,h in zip(cuts,cuts[1:]):
    if h>t[i]:continue
    u,w=rule(l,h)
    for x,y in zip(cuts,cuts[1:]):
     if x>=h:break
     v,z=rule(x,u[:,None] if x==l else y)
     A=-18*(K[a]@K[b])*D(a,v)*D(b,v)
     for r,s in [(a,b),(b,a)]:
      if y<=t[r]:A=A-18*(K[s]@p)*np.exp(-Q[r]*(t[r]-v))*D(s,v)/q
     val+=18*(K[j]@p)*np.sum((np.exp(-Q[i]*(t[i]-u))*D(j,u)*w)[:,None]*np.exp(-q*(u[:,None]-v))*A*z)
 return val
p=np.loadtxt(here/'all.csv',delimiter=',')
err=[]
for i,j,k,w,r,*_ in p:
 t=.048+.004*np.array([i,j,k,k])
 err.append(abs(test(t)-w-r))
print(max(err))
assert max(err)<1e-16
z=np.load(here.parent/'out/steady/anchor.npz')
for X,v in [(z['y'],0),(z['films'],z['var'])]:
 q=np.array([10,19,46])
 d=1+q*v/2
 def obs(i,j):
  w=np.sqrt(q)*X[:,[i,i,j],[0,1,2]]
  y=w/d
  return np.exp(2-(abs(w)**2/d).sum(-1)/2)*(y[:,0]*y[:,2]*y[:,1].conj()**2).real/(2*d.prod())
 f=(obs(4,0)-obs(0,4))/2
 print(f)
 assert abs(f).max()<=1
