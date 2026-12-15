from trees import *
import scipy.linalg as la
from functools import reduce
anchor=np.load(root/'out/steady/anchor.npz')['var']
def kron(xs):return reduce(np.kron,xs)
def basis(q):
 f=np.zeros((5,5));f[0,0]=f[4,4]=1.
 for j in range(1,4):f[j,j-1:j+2]=[1,-2*np.cosh(q*h),1]
 return f
def response(m,save=False):
 e=m+np.array([9,45,18,18])
 F=kron([basis(x) for x in e])
 Q=[np.exp(-x*h*abs(np.subtract.outer(np.arange(5),np.arange(5))))/x+np.eye(5)*v for x,v in zip(e,anchor[[0,2,1,1]])]
 Cov=kron(Q)
 R=calc(m,True).reshape(2,-1).T
 Z=calc(m,False).reshape(2,-1).T
 np.testing.assert_allclose(R.reshape(5,5,5,5,2),R.reshape(5,5,5,5,2).swapaxes(2,3),atol=1e-17)
 idx=np.arange(625).reshape((5,)*4)
 j=idx.swapaxes(2,3).ravel()
 T=F+F[j]
 T=(T-T[::-1])/4
 mask=((time>0)&(time<4)).sum(0)
 print('mass',m)
 for n in [0,2,3,4]:
  ids=np.flatnonzero(mask>=n)
  B=T[ids]
  _,d,p=la.qr(B.T,pivoting=True,mode='economic')
  B=B[p[:np.count_nonzero(abs(d.diagonal())>1e-9)]]
  a=B@R
  b=B@(R-Z)
  G=(B@Cov)@B.T
  Y=la.solve(G,a,assume_a='pos')
  I=a.T@Y
  W=Y.T@B
  print('filters,dim,delta,peak,sd,corr',n,len(B),abs(b).max(axis=0),abs(a).max(axis=0),np.sqrt(I.diagonal()),I[0,1]/np.sqrt(np.prod(I.diagonal())))
  if n>=3:assert abs(b).max()<1e-16
  if n==3:
   P=la.solve(I,W,assume_a='pos')
   print('dual rms',np.sqrt(np.diag(P@Cov@P.T)),'mean',P@Z,'max coefficient',abs(P).max())
   if save:np.savez(Path(__file__).with_name('weights.npz'),dual=P,best=W,stationary=R,finite=Z,gram=I)
if __name__=='__main__':
 response(1)
 response(2.670105867352688,True)
