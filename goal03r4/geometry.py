"""Certify the multiplication norm using nonnegative hidden convolution matrices."""
from itertools import product
from fractions import Fraction as F
import numpy as np
from threadpoolctl import threadpool_limits
def constant(cam,N):
 o=[(1,0,0),(1,1,0),cam]
 o+= [tuple(-z for z in p) for p in o]
 hidden=np.array([p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9 and p not in o])
 assert len(hidden)==117
 O=np.array(o);delta=hidden[:,None]-hidden[None,:]
 basis=np.array([[(delta==(i-j)).all(2) for j in O] for i in O],np.int64)
 best=F(0)
 for i in range(N+1):
  for j in range(N+1-i):
   x=np.array([i,j,N-i-j]*2,dtype=np.int64)
   M=np.einsum('i,j,ijkl->kl',x,x,basis)
   assert np.array_equal(M,M.T) and 0<=M.min() and M.sum(1).max()<=4*N*N
   rho=np.linalg.eigvalsh(M)[-1]
   v=np.linalg.solve((rho+0.0001)*np.eye(len(M))-M,np.ones(len(M)))
   a=np.ceil(v/v.max()*10**10).astype(np.int64)
   assert min(a)>0 and max(a)<=10**10 and 4*N*N*10**10<2**63
   rat=max(F(int(y),int(t)) for y,t in zip(M@a,a))/int(x@x)
   if rat>best:best=rat;pt=x[:3].copy()
   if i==9 and j==8 and N==24:
    u=a+np.array([a[np.flatnonzero((hidden==-k).all(1))[0]] for k in hidden])
    assert max(u)<=2*10**10
    ray=F(sum(int(y)*int(z) for y,z in zip(u,M@u)),int(x@x)*sum(int(y)**2 for y in u))
    floor=F('4.135') if cam==(1,2,0) else F('3.882')
    assert ray>floor
    print('real Rayleigh lower witness',ray,float(ray))
 return best,pt,best*(1+F(9,4*N*N))
if __name__=='__main__':
 with threadpool_limits(limits=1):
  for cam in [(1,2,0),(-2,-1,0)]:
   best,pt,bound=constant(cam,24)
   print(cam,pt,float(best),bound,float(bound))
