"""Original four-edge noisy B witness. Exact rational coefficients; no samples."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,prod
import sys
from mpmath import iv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'clock'))
from hit import H,prob,norm,sqrt,q,dims,h,c,actual,passive,R,rr
def coefficients():
 a=tuple(1-F('.001')*F('.975')*(u+F('1.67')) for u in q)
 b=tuple(prod(a[j] for j in range(3) if j!=i) for i in range(3))
 t=tuple(u**4-v**4 for u,v in zip(a,b))
 c1=F('-.115')
 C=(c1,(F('.92')*t[2]-c1*t[0])/t[1],F('-.92'))
 assert sum(x*y for x,y in zip(t,C))==0 and all(0<i<1 for i in a+b)
 return C
def num(x):
 if hasattr(x,'_mpi_'):return x
 return rr(x) if isinstance(x,F) else R(str(x))
def mean_charge(weights=None):
 # Includes separate correction K_rg -> K_g. Valid whenever the T term cancels
 # or is retained explicitly and all powers have absolute value at most one.
 weights=coefficients() if weights is None else weights
 assert len(weights)==3
 scale=max((abs(num(x))/R(y)).b for x,y in zip(weights,('.25','.32','1.2')))
 cap=F('2.24')
 # Universal fees scale homogeneously with the coefficient box.
 return scale*sum(actual(n,cap)+sum(passive(n,cap,120 if n<60 else 108)) for n in (48,52,56,60))/16
def hit_energy(n,noise):
 # Weighted hit contribution of the sum of two cubed endpoint energies
 cap=F('2.24')
 p=48
 m=H(2*p)*(norm*sqrt(R(65)))**(1/R(p))
 d=R('64.5')/c
 z=R(0)
 r=1+c
 shift=sum(q[i]*dims[i]*noise[i] for i in range(3))/2
 for j in range(1,n+5):
  u=prob(j,cap)
  t=m*u**(-1/R(p))
  for k in (n+1-j,n+5-j):
   if k<1:continue
   y=r**k*t+d*(r**k-1)+shift
   z+=u*3*c*r**(k-1)*(t+d)*y**2
 u=prob(64,cap)
 t=m*u**(-1/R(p))
 return z+2*u*(t+shift)**3
def second(weights=None,noise=('.000748','.000439','.000224'),verbose=False):
 weights=coefficients() if weights is None else weights
 assert len(weights)==len(noise)==3
 n=tuple(map(num,noise))
 total=sum(abs(num(w)) for w in weights)
 var=prod(1/R(i)+v for i,v in zip(q,n))
 # Pair powers use radial AM-GM and the exact bare complex moments
 P=sqrt(R(factorial(5))*factorial(2)/16)*var
 Q=sqrt(R(factorial(9))*factorial(4)/256)*var**2
 passive2=total**2*P/2
 # Rank-one analytic interpolation on the four-edge antisymmetric sum.
 passive4=2*total**4*Q
 stop=passive2+R('.228682')*sqrt(passive4)
 hit=total**2*sum(hit_energy(k,n) for k in [48,52,56,60])/(48*prod(q))
 if verbose:
  print('raw O: R second, R fourth, stopped second, hit term, total')
  print(*[float(t.b) for t in (passive2,passive4,stop,hit,stop+hit)])
 return stop+hit
def quote(lower_y,weights=None):
 """lower_y bounds E0[W Y], per .004. Subtracts replacement fee once."""
 z=num(lower_y)-mean_charge(weights)
 m=second(weights)
 if z.a<=0:return R(0)
 return 2*(4*h*z)**2/m
def verify():
 import numpy as np
 observed=np.load(here.parents[1]/'out/steady/anchor.npz')['var']
 assert observed.shape==(3,) and np.all(observed<np.array([.000748,.000439,.000224]))
 print('weights',coefficients(),tuple(map(float,coefficients())))
 for wt in [None,('.25','.32','1.2')]:
  fee=mean_charge(wt)
  print('normalized mean charge',fee)
  assert fee<R('3.50e-6')
  m=second(wt,verbose=True)
  print('normalized second',m/R('.004')**2)
  assert m<(R('.00117') if wt is None else R('.00236'))
if __name__=='__main__':verify()
