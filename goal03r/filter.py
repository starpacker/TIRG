"""Two-sided stationary OU tangent in Wick coordinates. Not a finite-drive calculation."""
import itertools as it, math
from collections import defaultdict,Counter
import numpy as np
from scipy.optimize import brentq
modes=[p for p in it.product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9]
a,b,c=[(1,i,0) for i in range(3)]
def neg(j):return tuple(-x for x in j)
def diff(i,j):return tuple(x-y for x,y in zip(i,j))
U=(a,c);V=(neg(b),neg(b))
def calc(scale,mass,h):
 def w(j,k):return -scale*sum(x*y for x,y in zip(j,k))
 q={j:mass-w(j,j) for j in modes}
 def rate(p):return sum(q[j] for j in p)
 def fac(p):return math.prod(math.factorial(n) for n in Counter(p).values())/math.prod(q[i] for i in p)
 def lag(p):
  E=rate(p);out=defaultdict(lambda:np.zeros(3))
  def put(z,t):
   z=tuple(sorted(z));x=rate(z)-E
   I=math.exp(-E*h)*(-math.expm1(-h*x)/x if x else h)
   out[z]+=I*np.array([t[0],t[1],x*.5])*t[2]
  for i,l in [p,p[::-1]]:
   for j in modes:
    k=diff(i,j)
    if k not in q:continue
    f=w(j,k)
    d=(q[i]*f+q[j]*w(neg(i),k)+q[k]*w(neg(i),j))/(q[i]+q[j]+q[k])
    put((j,k,l),(f,2*d-f,1))
    if j==neg(l):put((k,),(f,2*d-f,2/q[l]))
  return out
 u=lag(U);v=lag(V)
 X=np.zeros((2,2))
 for p,(f,r,o) in u.items():
  d,e,t=v[tuple(sorted(map(neg,p)))]
  X[len(p)//2]+=fac(p)*np.array([f*e-r*d,(f-r)*t+o*(e-d)])
 return X,math.exp(-h*rate(U))+math.exp(-h*rate(V))
def noise(h,r,m):
 # W(t)=Re[U(t)V(0)-U(0)V(t)], use two equal-spaced gaps,
 # average two nearest edges so witness is odd on a symmetric triple
 q=np.array([10,19,46])+m
 v=np.array([.000748,.000439,.000224])
 def C(j):return np.exp(-abs(j)*h*q)/q+v*(j==0)
 def e(i,j):return C(i-j)[0]*C(i-j)[2]
 def f(i,j):return 2*C(i-j)[1]**2
 d=[(2,0,1),(1,0,-r/2),(2,1,-r/2)]
 d+=[(j,i,-w) for i,j,w in d]
 return sum(u*w*e(i,k)*f(j,l)/2 for i,j,u in d for k,l,w in d)
if __name__=='__main__':
 np.set_printoptions(precision=13)
 m=brentq(lambda x:x-sum(.5/(1+x+9*sum(t*t for t in k)) for k in modes),0,8)
 for s,z,h in [(1,0,.1),(9,0,.004),(9,m,.004),(9,0,.008),(9,m,.008)]:
  x,r=calc(s,1+z,h)
  print('scale m h rho',s,z,h,r,'linear/cubic Wick by gg,gp',x,'sum',x.sum(0))
  if s==9:
   var=noise(h,r,z);y=.0004*x[:,0].sum()
   print('proxy mean variance info',y,var,2*y*y/var)
