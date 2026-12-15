"""OU connected four-point trees, finite or stationary lower integration limit."""
import numpy as np
from itertools import combinations,permutations
from pathlib import Path
root=Path(__file__).resolve().parents[1]
h=.004
xyz=np.array([[1,0,0],[1,2,0],[-1,-1,0],[-1,-1,0]])
time=np.indices((5,)*4).reshape(4,-1)
def calc(m,stationary):
 q=lambda k:m+9*(k@k)
 w=lambda j,k:-9*(j@k)
 e=np.array([q(i) for i in xyz])
 L=np.arange(4)[:,None]
 def cov(k):
  return (np.exp(-e[k]*h*abs(time[k]-L))/e[k],e[k]*np.where(time[k]>L,1,-1))
 def pair(i,k):
  a,b=cov(k)
  return (a*np.exp(-e[i]*h*(time[i]-L))*(time[i]>L),b+e[i])
 def impulse(i,k):
  return np.exp(-e[k]*h*abs(time[k]-time[i]))/e[k]
 def free(l,n):
  a,b=cov(l);c,d=cov(n)
  return a*c,b+d
 def integral(x):return np.expm1(h*x)/x
 # K(A,B), K(delta_i,B), K(A,delta_j)
 def causal(i,k,j,l,r,nested):
  a,b=pair(i,k)
  c,d=free(j,l) if nested else pair(j,l)
  ca=e[i]+e[k];cb=e[j]+e[l]
  v0=np.exp(-h*(e[j]*time[j]+e[l]*time[l]))/e[l]/(e[j] if nested else 1)
  u=v0/(cb+r) if stationary else np.zeros_like(v0)
  res=u*np.exp(-h*(e[i]*time[i]+e[k]*time[k]))/e[k]/(ca+cb)
  U=[u]
  for z in range(4):
   g=c[z]/(d[z]+r)
   res+=a[z]*((u-g)*integral(b[z]-r)+g*integral(b[z]+d[z]))
   u=(u-g)*np.exp(-r*h)+g*np.exp(h*d[z])
   U.append(u)
  left=impulse(i,k)*np.stack(U)[time[i],np.arange(time.shape[1])]
  right=0 if nested else impulse(j,l)*np.sum(a*(L>=time[j])*np.exp(-r*h*(L-time[j]))*integral(b-r),axis=0)
  return res,left,right
 result=np.zeros((2,time.shape[1]))
 for i,k,j,l in permutations(range(4)):
  p=xyz[i]+xyz[k];r=q(p)
  assert (p@p)<=9
  f=w(-xyz[k],p);g=w(-xyz[l],-p)
  z,x,y=causal(i,k,j,l,r,False)
  result[0]+=4*f*g*z/r
  result[1]-=2*(g*x+f*y)/r
  if j<l:
   z,x,_=causal(i,k,j,l,r,True)
   g=w(-xyz[j],-xyz[l])
   result[0]+=4*f*g*z
   result[1]-=2*g*x
 return result.reshape((2,5,5,5,5))
if __name__=='__main__':
 import sys
 sys.path.insert(0,str(root/'goal03r'))
 from filter import calc as old
 for m in [1,2.670105867352688]:
  t=calc(m,True)
  for step in [1,2]:
   def W(i,j):return t[:,j,j,i,i]-t[:,i,i,j,j]
   ref,rho=old(9,m,h*step)
   val=W(0,step*2)-rho*(W(0,step)+W(step,2*step))/2
   print('mass,step,filtered,prior',m,step,val,ref.sum(0))
   assert np.max(abs(val-ref.sum(0)))<1e-14
