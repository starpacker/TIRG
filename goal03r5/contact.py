from contrast import *
from collections import defaultdict
def powers(order=1):
 d=defaultdict(lambda:np.zeros(625))
 for i,t in enumerate(time.T):
  a,r=np.unique(t,return_inverse=True)
  for n in range(1,order+1):
   import itertools
   for jj in itertools.combinations_with_replacement(range(len(a)-1),n):
    d[tuple(r),jj][i]=np.prod(np.diff(a)[list(jj)])
 return np.stack(list(d.values())).T
def contact(m,order):
 q=m+np.array([9,45,18,18])
 Q=[np.exp(-x*h*abs(np.subtract.outer(np.arange(5),np.arange(5))))/x+np.eye(5)*v for x,v in zip(q,anchor[[0,2,1,1]])]
 H=kron([la.inv(la.cholesky(x,lower=True)) for x in Q])
 ix=np.arange(625).reshape((5,)*4).swapaxes(2,3).ravel()
 def odd(M):
  a=(M+M[ix])/2
  return (a-a[::-1])/2
 N=odd(np.column_stack([cubic(q),powers(order)]))
 R=odd(calc(m,True).reshape(2,-1).T)
 A=H@N
 u,d,_=la.svd(A,full_matrices=False)
 r=np.count_nonzero(d>d[0]*1e-10)
 U=u[:,:r]
 Y=H@R
 D=Y-U@(U.T@Y)
 W=odd(H.T@D)
 I=W.T@R
 print('order, rank, retained',order,r,I.diagonal()/np.sum(Y*Y,axis=0))
 if order==4:
  assert abs(I).max()<1e-14
  print('all stationary readouts annihilated')
  return
 P=la.solve(I,W.T,assume_a='pos')
 print('scale and response',np.sqrt(la.inv(I).diagonal()),P@R)
 print('max leakage',abs(P@N).max())
 for n in (3,4):
  B=np.load(Path(__file__).with_name(f'mom{n}.npy'))
  S=np.load(Path(__file__).with_name(f'slope{n}.npy'))
  print('cap, slope leakage, passive, paired',n,abs(P@S).max(),P@B[:,0],P@(B[:,1:]-B[:,[0]]))
 if order==1:
  assert abs(P@N).max()<1e-6
  np.savez(Path(__file__).with_name('contact.npz'),dual=P,gram=I)
if __name__=='__main__':
 for order in (1,2,3,4):contact(2.670105867352688,order)
