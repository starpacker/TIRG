"""Deterministic diagnostic only, not true MH: OU weak cubic response."""
import numpy as np
from itertools import product
K=np.array([9.,18.,45.]);q=K+2.67010586735269
time=np.arange(48,65,4)*.001
nu=np.array([.000748,.000439,.000224])
f=.01*(K.sum()-2*K)
def term(i,ts):
 j,k=[v for v in range(3)if v!=i];t=ts[i]
 z=sorted(set([0.,t]+[min(t,v)for v in ts]))
 # exact piecewise exponential integral
 res=0.
 for l,r in zip(z,z[1:]):
  m=(l+r)*.5
  # exp log exponent at l; derivative slope within segment
  exp0=np.exp(-q[i]*(t-l)-q[j]*abs(l-ts[j])-q[k]*abs(l-ts[k]))
  slope=q[i]-q[j]*np.sign(m-ts[j])-q[k]*np.sign(m-ts[k])
  d=r-l
  res+=exp0*(np.expm1(slope*d)/slope if slope else d)
 return 2*f[i]*res/(q[j]*q[k])
mu=np.array([sum(term(i,np.array(ts))for i in range(3))for ts in product(time,repeat=3)])
C=[np.exp(-a*abs(time[:,None]-time[None,:]))/a+n*np.eye(5) for a,n in zip(q,nu)]
cov=np.kron(np.kron(*C[:2]),C[2])*.5
R=np.eye(125)[::-1]
even=(mu+R@mu)/2; odd=(mu-R@mu)/2
for name,m in [('even',even),('odd',odd),('all',mu)]:
 w=np.linalg.solve(cov,m);J=m@w
 print(name,'ratio',np.sqrt(J),'information_estimate_micro_nat',.5*J*1e6,'mean_max',np.max(abs(m)), 'mu norm',np.linalg.norm(m))
 inds=np.argsort(abs(w))[-8:][::-1]
 print([(np.unravel_index(i,(5,5,5)),float(w[i]))for i in inds])
print('static ratio',mu[0]/np.sqrt(cov[0,0]))
