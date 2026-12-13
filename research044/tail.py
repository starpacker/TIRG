import numpy as np
from itertools import product
from mpmath import iv
from scipy.optimize import brentq
iv.dps=40
R=iv.mpf
qs,counts=np.unique([1+9*sum(t*t for t in x) for x in product(range(-3,4),repeat=3) if sum(t*t for t in x)<=9],return_counts=True)
qs=list(map(int,qs));counts=list(map(int,counts))
h=R('.001');c=R('.55')
m=h*h/2*sum(n*q*q for n,q in zip(counts,qs))
U=sum(n/(q+c) for n,q in zip(counts,qs))
ratio=iv.exp(3*c*c/2+U*U/8-c*U/2)
print('ratio',ratio)
a=[h**2*q**3*(1-h*q/2)/(2*(q+c)) for q in qs]
b=[h**3*q**4*(1-h*q)**2/(2*(q+c)) for q in qs]
def tail(w,t):
 x=np.array([float(z.mid) for z in w])
 def grad(l):return sum(counts*x/(1-2*l*x))-float(t.mid)
 if grad(0)>=0:return R(1)
 hi=.499999/max(x) if max(x)>0 else 10**9
 l=R(str(brentq(grad,0,hi))) if grad(hi)>0 else R(hi)
 p=ratio*iv.exp(-l*t)
 S=R(0)
 peak=R(0)
 for n,z in zip(counts,w):
  D=1-2*l*z
  assert D>0
  p*=D**(-R(n)/2)
  u=(z/D)**2
  S+=n*u
  if u.b>peak:peak=u.b
 if S>8*peak:
  k=iv.sqrt(2)/(4*iv.sqrt(S)*l)
  if k<1:p*=k
 return p
def bound(z,points):
 total=R(0)
 for l,r in zip(points,points[1:]):
  x,y=R(str(l)),R(str(r))
  g=R(str(z))/(x+y)
  total+=tail([u-g*v for u,v in zip(a,b)],m+g*x*y)
 total+=tail(b,R(str(points[-1]))**2)
 return total
for j in [1,2,3,4,5,6,8]:
 z=j/2
 p=bound(z,[0,.08,.18,.28,.4])
 print(z,p)
