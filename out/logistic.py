import numpy as np
from scipy.special import expit
from scipy.integrate import quad
def kern(s,l):
 if l>=0:return (-np.expm1(-l))**2*expit(s)*expit(l-s)
 # avoid the exponential explosion when integration against P
 return np.expm1(l)**2*expit(-s)*expit(s-l)
def quadkl(l,h=.5,n=158):
 s=h*np.arange(n+1)
 q=kern(s,l)+kern(s,-l)
 return h*(.5*q[0]+sum(q[1:]))
if __name__=='__main__':
 from math import exp,sqrt,pi
 # forward N(a,1) reverse N(-a,1). integrate over positive Y only
 for a in [1e-5,.1,1,2,4,5,6,8]:
  exact=2*a*a
  z=quad(lambda y:exp(-.5*(y-a)**2)/sqrt(2*pi)*quadkl(2*a*y),0,30,epsabs=exact*1e-11,epsrel=1.e-11)[0]
  print(a,exact,z,(exact-z)/exact)
  assert z<=exact*(1+1e-10)
  if a<=1:assert abs(z/exact-1)<1.e-10
 # 2 atoms with known likelihood
 for l in [.00000001,.01,.1,1.,10.,30.,60.,150.,1000.]:
  p=expit(l)
  t=l*(-np.expm1(-l))*p
  z=p*quadkl(l)
  print(l,t,z,t-z)
  assert z<=t*(1+1.e-12)
