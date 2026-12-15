"""Wick components of the exact shifted Gaussian divergence. No SDE simulations."""
import numpy as np
from itertools import product
from scipy.optimize import root
xyz=np.array([p for p in product(range(-3,4),repeat=3) if sum(t*t for t in p)<=9])
k=9*(xyz*xyz).sum(1)
def tuples(n):
 look=np.full((7,7,7),-1)
 look[tuple((xyz+3).T)]=np.arange(123)
 arrays=[]
 for i in range(123):
  ids=np.indices((123,)*(n-2)).reshape(n-2,-1).T
  u=np.column_stack((np.full(len(ids),i),ids))
  w=-xyz[u].sum(1)
  mask=(abs(w)<=3).all(1)
  out=look[tuple((w[mask]+3).T)]
  arrays.append(np.c_[u[mask],out][out>=0])
 return np.vstack(arrays)
p3=tuples(3);p4=tuples(4)
def costs(b,r,a):
 q=k+r
 v=(1/q).sum()
 A=(k/q).sum()
 c=.02*A-b*(1+v/2)-b**3/6
 e=r-1-(b*b+v)/2
 obs=[np.array([c*c/a[61],c*c/a[61]]),np.array([e*e/(q*a),e*e/(q*a)]).sum(1)]
 by_k=np.zeros((2,3,123))
 by_k[0,0,61]=by_k[1,0,61]=c*c/a[61]
 by_k[:,0]+=e*e/(q*a)
 for j,t in enumerate([p3,p4],1):
  K=k[t]
  Q=q[t];W=a[t]
  y=.01*(K.sum(1)[:,None]-2*K)-b/2 if j==1 else np.full_like(Q,-1/6)
  h=W[:,0]*(Q*y).sum(1)/(W*Q).sum(1)
  F=(2 if j==1 else 6)/Q[:,1:].prod(1)/W[:,0]
  by_k[0,j]=np.bincount(t[:,0],F*y[:,0]**2,minlength=123)
  by_k[1,j]=np.bincount(t[:,0],F*h*h,minlength=123)
  obs.append(by_k[:,j].sum(1))
 return np.array(obs),by_k
def equations(v):
 b,r=v
 s=(1/(r+k)).sum()
 return [.02*(k/(r+k)).sum()-b*(1+s/2)-b**3/6,r-1-(b*b+s)/2]
if __name__=='__main__':
 m,r=root(equations,[.82,3.]).x
 for b,t in [(0.,2.670105867352688),(.82,2.670105867352688),(m,r)]:
  for a in [k+1,k+t]:
   s,g=costs(b,t,a)
   print('b,r,a0',b,t,a[61],flush=True)
   print('force squares by Wick degree\n',s)
   print('RMS before/after',np.sqrt(s.sum(0)),'zero part',np.sqrt(g[:,:,61].sum(1)),flush=True)
