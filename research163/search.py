from pathlib import Path
import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import roots_legendre
h=Path(__file__).resolve().parent
table=np.loadtxt(h.parent/'research136/clock.csv',delimiter=',')
_,f,u=table[:,1:].T/1e13
l=table[:,0]/1000
x,w=roots_legendre(100)
def calc(z,delta,verbose=False):
 a,d=z
 s=a+d
 t=np.exp(-s/2)
 v=1-np.exp(-d)
 A,C=np.linalg.solve([[d-v,(1-t)**2],[v,t*(1-t)]],[s*(1-t*t),1+(s-1)*t*t])
 if C<4 or A<1 or a/np.tanh(a/4)>C or s/np.tanh(s/4)<C:return 1
 def integral(x0,x1,g):
  y=x0+(x+1)*(x1-x0)/2
  X=np.arccosh(np.exp(y))
  p=np.exp(-(X[:,None]-2*l)**2/(4*l))+np.exp(-(X[:,None]+2*l)**2/(4*l))
  return (w*g(y)/np.sqrt(1-np.exp(-2*y)))@p*(x1-x0)/2/np.sqrt(4*np.pi*l)
 tail=integral(a,s,lambda y:A*(y-a+np.expm1(a-y)))+integral(s,12,lambda y:-np.expm1(-y)*y-C*np.expm1(-y/2)**2)
 ans=C*delta+tail+u+(A-1)*f
 j=ans.argmin()
 if verbose:print(z,A,C,l[j],tail[j],ans[j])
 return ans[j]
for delta in [.004709,.00375,.001443]:
 res=differential_evolution(calc,[(1,3),(.002,.5)],args=(delta,),seed=163,tol=1e-9)
 calc(res.x,delta,True)
