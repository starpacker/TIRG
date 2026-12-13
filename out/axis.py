"""One axis pressure with analytic change of origin. No random samples."""
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from math import sqrt,pi
def k(z,a,s):
 # coordinate relative to +a component
 p=np.exp(-z*z/2)/sqrt(2*pi)
 q=np.exp(-(z+2*a)**2/2)/sqrt(2*pi)
 l=2*a*(z+a)
 return np.expm1(-np.abs(l))**2*(np.where(l>0,p,0)*expit(s)*expit(l-s)+np.where(l<=0,q,0)*expit(-s)*expit(s-l))
for a,s in [(1e-5,0),(1,1),(7,102),(sqrt(51),102),(20,102),(300,102)]:
 cuts=sorted(set([-2*a-14,-2*a+14,-14,14,-a]))
 exact=sum(quad(k,u,v,args=(a,s),epsabs=1.e-24 if a<1.e-4 else 2e-14)[0] for u,v in zip(cuts,cuts[1:]))
 def run(b):
  j=np.arange(-int((2*a+14)/b),int(14/b))
  return sum(k((j+.27)*b,a,s))*b
 fine=run(.004)
 print(a,s,exact,run(1.),run(.1),fine)
 assert abs(fine-exact)<1.e-12
