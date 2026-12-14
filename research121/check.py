# Period-five stationary matched-moment family in proof.md.
from math import comb,factorial,log,exp
from fractions import Fraction as F
import numpy as np
w=np.array([1,2,0,0,0])
same=[int(w@np.roll(w,i)) for i in range(5)]
rev=[int(w@np.roll(w[::-1],i)) for i in range(5)]
print(same,rev)
def tensor(k):
 return F(2*sum(a**k-b**k for a,b in zip(same,rev)),5**(k+1))*F(comb(k,k//2),2**k)
for n in [4,8,16,32,64,128,256]:
 def delta(k):return sum((-1)**j*comb(n,j)*(2*j-n)**k for j in range(n+1))
 assert all(delta(k)==0 for k in range(n))
 assert delta(n)==2**n*factorial(n)
 assert tensor(n)>F(1,10*(n+1))
 def term(k):
  diff=delta(k)
  return -2*n-2*n*log(2)+2*log(diff)-1.5*k*log(n)-log(factorial(k))+log(float(tensor(k)))
 a=term(n)
 b=a+log(sum(exp(term(k)-a) for k in range(n,2*n+2,2)))
 print(n,'log leading',a,'log partial',b,'scale',-b/(n*log(n)))
