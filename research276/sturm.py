import sympy as sp
import math
from mpmath import iv
iv.dps=38
x=sp.Symbol('x')
R=iv.mpf
def test(N,u):
 t=sp.Rational(u,1000)
 f=sp.Poly(sum(t**j*sp.hermite_prob(j,x)/math.factorial(j) for j in range(N+1)),x)
 assert sp.polys.polytools.count_roots(f,-sp.oo,sp.oo)==0
 b=(R(u)/1000)**2
 # norm weighted by inverse true density
 q=sum(b**j/math.factorial(j)*(b**(N+1-j)/math.factorial(N+1-j))**2 for j in range(N+1))
 q+=b**(N+1)/math.factorial(N+1)/(1-b/(N+2))
 err=iv.exp(3*b)*q
 print(N,u,(8*iv.sqrt(err)).b)
 return 8*iv.sqrt(err)
for n in (4,6,8,10,12,14,16):
 test(n,358)
