from static import compute,src,F,isqrt
from math import factorial
m,v,w=F('.001771'),F('.0000002413'),F('.0000031')
assert all(x<y for x,y in zip(compute(),[m,v,w]))
def root(x):return F(isqrt(int(x*10**50))+1,10**25)
def expup(x):
 assert 0<=x<=1
 return sum(x**j/factorial(j) for j in range(18))+2*x**18/factorial(18)
Y=F(0)
for j in range(64):
 X=2*j*m
 assert Y>=3*X**2 and 2*m*m>v
 Y+=12*(m*X+root(v*(Y-X**2))+m*m+v)
b=64*m
d=F('.07'); beta=F('.03');c=F('.22')
# rational slope strictly below exp(-d)
a=F('.93239')
assert a*expup(d)<1
q=a/96+beta/4
alpha=a*a/(16*beta)-F(1,3)
assert (c*c-F(1,24))**2<4*(F(1,2)-2*c)/720
assert c*c>beta*F('2.72')/2
assert (a*(1+d)/2)**2/(8*q)-alpha<F(1)/expup(F(1))
assert beta*(1+d)<2*q
loss=2*q*Y+alpha*4096*v
t=F('.01339')
for x in [0,b]:
 B=1+a*(1+d)*x+4*beta*x*x-loss
 assert B*(1+t)>expup(x) or (x>t and B>expup(x-t))
 print('b Y B rho',float(x),float(Y),float(B),float(B/expup(x)))
r=expup(t)-1
assert 36*r<1
for n in [24,26,28]:
 K=8192
 z=0
 for j in range(1,K+1):
  u=F(6*j,K)**2
  z+=int(10**24*(1-r*u)**n/(1+u))
 ans=F(6*z,K*10**24)*F(7,22)/expup(n*t)
 print('right sum',n,float(ans))
 if n==26:assert ans>F('.2')
