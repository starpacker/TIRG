from fractions import Fraction as F
from math import factorial,isqrt,prod
from collections import defaultdict
N=6
def moment(d,k):
 return F(4168,1000)**(d*k//2)*prod(range(1,d*k,2))
def root(x,n):
 assert n==2
 return F(isqrt(int(x*10**30))+1,10**15)
def norm(c,k,even=False):
 return sum(v*F(1,50)**b*root(moment(d,k),k) for (d,b),v in c.items() if not even or (b>0 and b%2==0))
def step(c):
 out=defaultdict(F)
 for (d,b),v in c.items():
  if d<1:continue
  if d>1:out[d-2,b]+=123*d*(d-1)*v
  out[d,b]+=82*d*v
  out[d+1,b+1]+=81*d*v
  out[d+2,b]+=F(d,6)*v
 return out
A=F(4168,1000)
def expmin(x):return sum(F(x)**i/factorial(i) for i in range(500))
assert expmin(F(13,6))>F('8.7')
assert A*A/8<F('2.18')
assert F('2.18')<F('2.19') and expmin(F('2.19'))<9-F('1e-5')
# elementary upper e^.7>2, log 3>1.095 by series remainder
assert expmin(F('.7'))>2
assert sum(F('1.095')**i/factorial(i) for i in range(16))+2*F('1.095')**16/factorial(16)<3
stop=1200
T=F(1,1000000)
assert stop/4-3-F(123,2)*F('.7')-3300*T>250
assert F(11,10000)*stop**2*T<F('2.19')
def radial(c):
 return sum(v*F(1,50)**b*root(123**d*prod(range(123,123+2*d,2)),2) for (d,b),v in c.items())
c={(2,0):F(1)}
terms={}
for i in range(1,N+1):
 c=step(c)
 terms[i]=3*norm(c,2,True)/factorial(i)
 print(i,float(terms[i]))
remainder=(27*norm(c,2)+radial(c)/expmin(125))/factorial(N)
print('rem',float(remainder))
t=F(1,100000000)
err=sum(terms[i]*t**(i-2) for i in range(3,N))+remainder*t**(N-2)
print('err',float(err))
assert err<F('.013')
assert 2*F('.0228')-3*err>F('.007')
assert F('.007')/2*(1-F(3,4)**2)>F('.0015')
assert F('.0015')**2/(2*16000)>F('7e-11')

de=sum(i*terms[i]*t**(i-2) for i in range(3,N))+N*remainder*t**(N-2)
print('derivative error',float(de))
assert F('.0456')-de>F('.007')
