from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from numpy.polynomial import chebyshev as C
here=Path(__file__).resolve().parent
def proj(X,W):
 a=logsumexp(X,axis=1)+np.log(W)
 return np.exp(a-logsumexp(a)),np.tanh((X[:,0]-X[:,1])/2)
def central(u):
 return u*u*(2+46*u*u)
def trial(i):
 data=np.load(here.parent/f'research147/piece{i}.npy')
 grid=np.loadtxt(here.parent/f'research146/grid{i}.txt')
 z=(grid[1:,0]-grid[1:,0].mean())/.003
 raw=data[1:].reshape(12,2,-1,2)
 true=grid[1:,2:3]+grid[1:,3:5]
 w=grid[1:,1]
 M,x=proj(true,w)
 target=M@x
 for k,name in [(4,'direct'),(4,'piece'),(8,'piece')]:
  ids=[0,4,7,11] if k==4 else [0,1,3,5,6,8,10,11]
  def fit(a):
   # remove the constant to limit cancellation
   b=a.reshape(12,-1)
   return (C.chebval(z,C.chebfit(z[ids],b[ids]-b[ids[0]],k-1)).T+b[ids[0]]).reshape(a.shape)
  if name=='direct':approx=fit(true)
  else:
   y=fit(raw)
   approx=logsumexp(y[:,:,0,:]+np.minimum(0,y[:,:,1:,:]).sum(2),axis=2)-np.log(2)
  for tilt in ([0,.4] if k==8 else [0]):
   aq=approx+tilt*z[:,None]*np.array([1.01,.99])
   nu,h=proj(aq,w)
   r=M/nu
   accept=np.minimum(1,r[None,:]/r[:,None])
   U=x[:,None]+accept*(h[None,:]-h[:,None])-h[None,:]+nu@h
   P=M[:,None]*nu[None,:]
   err=abs((U*P).sum()-target)
   assert err<2e-15 and np.max(abs(U))<=3
   var=((U-target)**2*P).sum()
   yield [i,k,int(name=='piece'),tilt,abs(nu@h-target),err,((x-target)**2*M).sum(),var,M@central(x),(P*central(U)).sum(),central(target)]
a=np.array([q for i in range(8) for q in trial(i)])
np.savetxt(here/'raw.txt',a)
for row in a.reshape(8,4,-1).transpose(1,0,2):
 print(row[0,1:4],'max bias, corrected',row[:,4:6].max(0),'mean variances and bounds',row[:,6:].mean(0))
