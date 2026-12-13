from itertools import permutations
import numpy as np
from scipy.integrate import quad
K=np.array([[1,0],[1,2],[-1,-1],[-1,-1]])
q=lambda x:1+9*x@x
m=sum(q(x) for x in K)
def coeff(t):
 out=0
 for i,j,l,r in permutations(range(4)):
  p=K[i]+K[j]
  if q(p)>82:continue
  k=[p,K[l],K[r]]
  val=0
  for e in range(3):
   s,u=[x for b,x in enumerate(k) if b!=e]
   val+=-18*(s@u)/(q(s)*q(u))
  val*=9*(K[j]@p)/q(K[j])
  w=sum(q(x) for x in k)
  out+=val*quad(lambda x:np.exp(-m*(t-x))*(-np.expm1(-w*x))/w,0,t,epsabs=1e-16)[0]
 return out
x=(coeff(.064)-coeff(.048))/2
print('raw',x)
assert abs(x+2.25641613768639e-7)<1e-18
