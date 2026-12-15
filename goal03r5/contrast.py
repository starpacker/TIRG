"""Eliminate first-law variations using the raw time profiles, before fitting."""
from filtering import *
def nuisance(e):
 T=time*h
 decay=np.exp(-e[:,None]*T)
 f=[]
 # quartic and all fifth-order remnants: one arbitrary time profile per changed leg
 for i in range(4):
  for j in range(5):
   f.append((time[i]==j)*np.delete(decay,i,axis=0).prod(0))
 # one ordinary leg contracted against one force child
 for i,k in permutations(range(4),2):
  r=e[0]-9+9*sum((xyz[i]+xyz[k])**2)
  t=T[i];u=T[k];x=np.minimum(t,u)
  # independent initial field. contraction is the OU innovation covariance
  rest=np.delete(decay,[i,k],axis=0).prod(0)/e[k]
  f.append(rest*np.exp(-r*t)*(np.exp(-e[k]*abs(t-u))-np.exp(-e[k]*(t+u))))
  def I(a,x):return np.expm1(a*x)/a
  a=e[i]-r
  val=np.exp(-e[k]*u)*I(a+e[k],x)+np.exp(e[k]*u)*(I(a-e[k],t)-I(a-e[k],x))-np.exp(-e[k]*u)*I(a-e[k],t)
  f.append(rest*decay[i]*val)
 return np.stack(f).T
def cubic(e):
 T=time*h
 decay=np.exp(-e[:,None]*T)
 f=[decay.prod(0)]
 for i,k in combinations(range(4),2):
  r=e[0]-9+9*sum((xyz[i]+xyz[k])**2)
  rest=np.delete(decay,[i,k],axis=0).prod(0)
  force=match=0
  for j,l in [(i,k),(k,i)]:
   t=T[j];u=T[l];x=np.minimum(t,u)
   match=match-rest*np.exp(-r*t-e[l]*abs(t-u))/e[l]
   def I(a,x):return np.expm1(a*x)/a
   a=e[j]-r
   val=np.exp(-e[l]*u)*I(a+e[l],x)+np.exp(e[l]*u)*(I(a-e[l],t)-I(a-e[l],x))
   force=force+2*(9*xyz[l]@(xyz[i]+xyz[k]))*rest*decay[j]*val/e[l]
  f.extend((force,match))
 return np.stack(f).T
def solve(m,save=False,switch=False):
 e=m+np.array([9,45,18,18])
 Q=[np.exp(-x*h*abs(np.subtract.outer(np.arange(5),np.arange(5))))/x+np.eye(5)*v for x,v in zip(e,anchor[[0,2,1,1]])]
 Cov=kron(Q)
 H=kron([la.inv(la.cholesky(z,lower=True)) for z in Q])
 ix=np.arange(625).reshape((5,)*4).swapaxes(2,3).ravel()
 def odd(M):
  a=(M+M[ix])/2
  return (a-a[::-1])/2
 N=odd(cubic(e) if switch else nuisance(e))
 R=odd(calc(m,True).reshape(2,-1).T)
 Z=odd(calc(m,False).reshape(2,-1).T)
 A=H@N
 u,d,_=la.svd(A,full_matrices=False)
 r=np.count_nonzero(d>d[0]*1e-10)
 U=u[:,:r]
 Y=H@R
 D=Y-U@(U.T@Y)
 W=odd(H.T@D)
 I=W.T@R
 print('m, forbidden rank, cutoff',m,r,d[r-1:r+1])
 print('stationary vs zero-start tangent leakage',abs(W.T@(Z-R)).max())
 print('score ratios and retained fractions',np.sqrt(I.diagonal()),I.diagonal()/np.sum(Y*Y,axis=0))
 print('correlation',I[0,1]/np.sqrt(np.prod(I.diagonal())))
 P=la.solve(I,W.T,assume_a='pos')
 sig=np.sqrt(np.diag(P@Cov@P.T))
 print('separated rms, equivalent g2 proxy, nuisance leakage',sig,2*(.0004/sig[0])**2,abs(P@N).max())
 assert np.max(abs(P@Z-np.eye(2)))<1e-9
 assert np.max(abs(P@N))<1e-7
 assert np.max(abs(P@Cov@P.T-la.inv(I)))<1e-7
 if save:np.savez(Path(__file__).with_name('switch.npz' if switch else 'contrast.npz'),dual=P,gram=I,m=m)
if __name__=='__main__':
 solve(1)
 solve(2.670105867352688,True)
 print('OU preparation of Wick degree <= 3')
 solve(1,switch=True)
 solve(2.670105867352688,True,True)
