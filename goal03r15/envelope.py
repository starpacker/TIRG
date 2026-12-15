"""Pointwise quartic comparison on Gaussian quadrature nodes."""
from mixed import *
from scipy.linalg import eigh,solve
def blocks(z,N,R,arm,K,lam,alpha):
 a0,lin,S,f,value,der=arm
 # h(W) = 1 + alpha ||W||^2
 B=np.diag(k+1)+.5*spec(physical(z)**2)[D]-.02*mult(k*z)
 def square(v):
  return .0001*np.diag(k**2)-.01*(k[:,None]+k[None,:])*mult(v)+spec(physical(v)**2)[D]
 Z=B-1.5*square(.5*z)
 Y=B-1.5*square(.5*z+f/(6*lam))-S/lam
 NN=N@N
 Y-=alpha*(dot(N,N)*np.eye(n)+2*NN)
 p=R+lin/lam
 if K==L[3]:
  T=np.isin(k,K)/(24*np.sqrt(2)*3*np.sqrt(3))
 elif K==L[4]:
  T=np.isin(k,K)*2/(12*np.sqrt(3)*3*np.sqrt(3))
 else:raise ValueError
 return Y,Z,p,T/lam
def low(A):
 scale=1/np.sqrt(q)
 return eigh(A*scale[:,None]*scale[None,:],subset_by_index=[0,0],eigvals_only=True)[0]
def bound(bl,R,alpha,ratio=.3,safety=.3):
 Y,Z,p,T=bl
 # T s <= T*(ratio+alpha*s^2/(4 ratio))/sqrt(alpha)
 B=Z-np.diag(T/(4*ratio*np.sqrt(alpha)))
 y=low(Y)
 z=low(B)
 if z<=0:return [y,z,-100,np.nan]
 pay=alpha*dot(R,solve(B,R,assume_a='pos'))/(4*safety)
 A=Y-np.diag(T*ratio/np.sqrt(alpha)+pay)
 x=low(A)
 a=(1-safety)*z*q.min()*alpha
 # negative remainder -a||w||^4 <= -2a u||w||^2+a u^2
 if x>0:
  return [y,z,x,.25*dot(p,solve(A,p,assume_a='pos'))]
 eig,V=eigh(A)
 w=np.abs(V.conj().T@p)**2
 t=max(0,-eig[0])
 from scipy.optimize import brentq
 f=lambda v:.25*sum(w/(eig+v)**2)-v/(2*a)
 t+=max(1.e-12,1.e-12*t)
 if f(t)>0:
  upper=t+1000
  while f(upper)>0:upper*=2
  t=brentq(f,t,upper)
 value=.25*sum(w/(eig+t))+t*t/(4*a)
 return [y,z,x,value]
def report(a):
 for ls,arr in zip(lams,np.moveaxis(a,1,0)):
  print('params',ls,'min',np.min(arr,axis=0),'med',np.nanmedian(arr,axis=0),'failure',np.isnan(arr[:,-1]).sum(),'mean',np.mean(arr[:,-1]),'max',np.nanmax(arr[:,-1]),flush=True)
lams=[(l,a,r) for l in [.00175,.00225,.00275] for a,r in [(.5,.5),(1.,.3),(2.,.28),(4.,.2)]]
if __name__=='__main__':
 rng=np.random.default_rng(20261215)
 compare=noise(1+.4*k)
 K=L[3];data=[]
 for j in range(int(sys.argv[1])):
  z=gsample(rng)
  N,R=compare(z)
  arm=case(z,N,R,K)
  data.append([bound(blocks(z,N,R,arm,K,l,a),R,a,s) for l,a,s in lams])
  if j==19:report(np.array(data))
 report(np.array(data))
 np.savez(here/'envelope.npz',params=lams,values=data)
