from math import *
from fractions import Fraction as F
from itertools import product
K=[1+9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9]
n=len(K)
h=.001
a=sum(1/i for i in K)
b=sum(K)
def mom(p):return (prod(range(1,p,2)))**(1/p)
def x(p):return sqrt(a)*mom(p)
def g(p):return sqrt(b)*mom(p)+sqrt(n)/6*x(3*p)**3
def y(p):return sqrt(a+2*h*n)*mom(p)+h*sqrt(n)/6*x(3*p)**3
def trace(f):return sum(Ki**3 for Ki in K)+1.5*sum(Ki**2 for Ki in K)*f(2)**2+.75*b*f(4)**4+n*f(6)**6/8
j=(trace(x)+2*trace(y))/3
k=(b+n*x(4)**2/2)*y(4)*((b+2*h*sum(i*i for i in K))**.5*mom(4)+82*h*sqrt(n)/6*x(12)**3+sqrt(n)/6*y(12)**3)
print([x(i) for i in (2,4,6)],[y(i) for i in (2,4,6,12)],g(4),j,k)
print(h**3*((j+k)/4+x(4)*g(4)**3/12))
