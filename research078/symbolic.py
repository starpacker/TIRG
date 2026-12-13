from fractions import Fraction as F
from math import prod
# Independent polynomial expansion in one real coordinate
import sympy as s
t,x,w,g=s.symbols('t x w g',real=True)
G=x+x**3/6
b=-G+g*x**2
y=x+t*w+t*t*b
A=(y-x)**3*(x+y)/24+t**2*(G**2-G.subs(x,y)**2)/4
a=s.expand(A).coeff(t,3)
def avg(f):
 return sum(v*2**(m//2)*prod(range(1,m,2)) for (m,),v in s.Poly(f,w).terms() if m%2==0)
assert s.simplify(avg(a*w)-x+s.diff(G,x)*G)==0
def L(f):return b*s.diff(f,x)+s.diff(f,x,2)
for n in range(1,7):
 f=x**n
 diff=s.expand(f.subs(x,y)-f)
 weak=avg(diff.coeff(t,4)+diff.coeff(t,1)*a/2)-L(L(f))/2
 claimed=((x-s.diff(G,x)*G-s.diff(b,x)*b-s.diff(b,x,2))/2*s.diff(f,x)-s.diff(b,x)*s.diff(f,x,2))
 assert s.expand(weak-claimed)==0
 print(n,s.factor(weak))
