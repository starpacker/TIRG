import numpy as np
from scipy.special import ndtr,ndtri,roots_legendre
from scipy.optimize import differential_evolution
from pathlib import Path
root=Path(__file__).resolve().parents[1]
data=np.loadtxt(root/'research136/clock.csv',delimiter=',')[::-1]
l=data[:,0]/1000
p,f,u=data[:,1:].T/1e13
r=2*ndtr(ndtri(p)-np.sqrt(2*l))
x,w=roots_legendre(64)
def obj(z,delta=.00327,show=False):
 a,b,h=z
 def contact(s):
  g=s/np.tanh(s/4)
  return (s*(1-np.exp(-s))-(s-a-1+np.exp(a-s)))/(1-np.exp(-s/2))**2
 from scipy.optimize import minimize_scalar
 s=minimize_scalar(lambda q:-contact(q),bounds=(a,10),method='bounded').x
 C=contact(s)
 k=a-b
 y=8+(x+1)*(k-8)/2
 X=np.arccosh(np.exp(y[:,None]+l))
 prob=np.exp(-(X-2*l)**2/(4*l))+np.exp(-(X+2*l)**2/(4*l))
 front=(w*(y-k+np.expm1(k-y)))@(prob/np.tanh(X))*(8-k)/2/np.sqrt(4*np.pi*l)+f
 t=np.maximum(0,l[1:]-b)
 back=np.r_[0,np.cumsum(np.diff(l)*np.exp(k)*(np.exp(t/h)-np.exp(-t))*r[:-1])]+u-f
 ans=C*delta+(1+h)*front.min()+back.min()
 if show:print(a,b,h,s,C,l[front.argmin()],front.min(),l[back.argmin()],back.min(),ans)
 return ans
for delta in [.00062182]:
 z=differential_evolution(obj,[(1,3.4),(.29,.37),(.04,1)],args=(delta,),seed=178,tol=1e-6)
 obj(z.x,delta,True)
print(r[:4])

