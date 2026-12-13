import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp
from math import exp,log,sqrt,pi,tanh,cosh
for z in [2.3,2.4,2.5,2.6]:
 c=z/tanh(z/4)
 a=np.arccosh(exp(z))
 def integrand(x):
  y=np.logaddexp(x,-x)-log(2)
  v=(1-exp(-y))*y-c*(1-exp(-y/2))**2
  return v*sum(exp(-(x+w)**2/1.64) for w in [-.82,.82])/sqrt(1.64*pi)
 val=quad(integrand,a,np.inf,epsabs=1e-14)[0]
 print(z,val)
 assert val<[.000606,.000458,.000342,.000252][round(z*10)-23]
d=exp(.00818)-1
r=quad(lambda x:(1-d*x*x)**42/(1+x*x),0,8)[0]*exp(-42*.00818)/pi
print('risk',r)
assert r>.20268
