import numpy as np
from itertools import product
# finite arithmetic diagnostic only, no non-lattice claim for the diagnostics
K=np.array([[.2,.7,.1],[.1,.2,.7],[.7,.1,.2]])
E=np.array([[.7,.2,.1],[.15,.75,.1],[.15,.05,.8]])
u=np.array([.8,.15,.05])
p=np.ones(3)/3
def path(K,u,y):
 w=u.copy()
 for j in y:w=(w*E[:,j])@K
 return w.sum()
def tilt(y,z):
 a=p.copy();b=p.copy()
 w=1
 for j in y:
  a=a*E[:,j]
  b=b*E[:,j]
  w*=a.sum()**(1-z)*b.sum()**z
  a=(a@K)/a.sum()
  b=(b@K.T)/b.sum()
 return w
for z in (.5,.5+.71j):
 errs=[]
 for y in product(range(3),repeat=5):
  r=path(K,u,y)**(1-z)*path(K,u,y[::-1])**z
  def tail(y,d):
   v=[(path(K,u,y[:i])/path(K,p,y[:i]))**d for i in range(6)]
   return np.diff([0]+v)
  A=tail(y,1-z);B=tail(y[::-1],z)
  errs.append(abs(r-tilt(y,z)*np.outer(A,B).sum()))
 print(z,max(errs))
 assert max(errs)<1e-14
