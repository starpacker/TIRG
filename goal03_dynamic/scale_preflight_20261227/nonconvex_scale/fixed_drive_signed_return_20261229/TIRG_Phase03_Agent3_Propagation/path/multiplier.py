"""Dimension-free bivariate multiplier estimates, original Peano row, omega=50."""
from fractions import Fraction as F
from math import factorial
h=F(1,250)
w=50
r=w*h
a=4*(r+F(25,12))
def ex(x):
    assert 0<=x<=20
    lo=sum(x**n/factorial(n) for n in range(120))
    return lo,lo+2*x**120/factorial(120)
def band(d):
    z=ex(h*d)[1]-1
    c=2*z**3*(a+(a-1)*z)
    v=d*c/4
    m=2*(w-d)
    return v/m,c/(2*m)+v/m**2
def weight(n):
    return (F([35,-104,114,-56,11][n],12)-2*r*F([-25,48,-36,16,-3][n],12))
def tail(x,y):
    # Lower endpoints x,y. Integrate over t analytically.
    def f(n,x):
        v=n*h*(x-w)
        if v>=0:
            l,u=ex(v)
            return 1/u,1/l
        return ex(-v)
    def ds(n,x,y):
        if x==y:return n*h*f(n,x)[1]
        l,u=sorted([x,y])
        return (f(n,l)[1]-f(n,u)[0])/(u-l)
    d1=sum(abs(weight(n))*ds(n,x,y) for n in range(1,5))/h**2
    d2=sum(abs(weight(n))*n*h*ds(n,x,y) for n in range(1,5))/h**2
    return d1/(x+y),d2/(x+y)+d1/(x+y)**2
def show(label,v):print(label,*[-(-x*10**9//1) for x in v])
print('operator bounds in 1e-9 units')
for d in [20,21,25,30,40]:show('band '+str(d),band(d))
for lo in [100,200,300,400,600,1000]:
    show('both high '+str(lo),tail(lo,lo))
    show('one high '+str(lo),tail(29,lo))
assert band(20)[0]<F(945,1000000)
assert band(20)[1]<F(111,10**6)
