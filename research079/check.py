# Independent scalar check by integrating actual rejection loss split at polynomial roots
from numpy.polynomial import Polynomial as P
import numpy as np
from scipy.integrate import quad
from math import exp,expm1,pi,sqrt
def test(x,g):
 G=lambda v:v+v**3/6
 b=-G(x)+g*x*x
 J=1+x*x/2
 w=P([0,1])
 a=x*w**3/12-G(x)*J*w/2
 da=w**3/12-(J**2+G(x)*x)*w/2
 f=lambda z:z**3-2*z
 d=3*x*x-2
 e=6*x
 def integ(q,p):
  points=sorted(r.real for r in p.roots() if abs(r.imag)<1e-8 and abs(r.real)<14)
  return quad(lambda z:q(z)*exp(-z*z/4)/sqrt(4*pi),-14,14,points=points,epsabs=1e-12,limit=100)[0]
 M=integ(lambda z:z*z*abs(a(z)),a)/4
 dm=integ(lambda z:z*z*np.sign(a(z))*da(z),a)/4
 target=-M*e-(dm+b*M)*d
 leading=(x-J*G(x))*d/2
 row=[]
 for t in [.04,.02,.01,.005,.0025]:
  y=x+t*w
  A=(t*w)**3*(x+y)/24+t*t*(G(x)**2-G(y)**2)/4
  A.coef[0]=0
  actual=integ(lambda z:expm1(min(0,A(z)))*(f(y(z))-f(x))*exp(t*b*z/2-t*t*b*b/4),A)
  row.append((actual/t**4-leading)/t)
 print(x,g,M,target,*row)
 assert abs(row[-1]-target)<.03*(1+abs(target))
for x in [-1.4,-.3,.6,1.2]:
 for g in [0,.02]:test(x,g)
