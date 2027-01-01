"""Three thermal weights, short-time secant and final margin. Adapted from hidden/check_shared.py."""
from fractions import Fraction as F
import pathlib
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "phases"))
from check_terminal import pi, a, n, root, down, up

N = 256
beta, a2 = F('.234'), F('0.0972')
Z,G,Q = F('7.25'),F('1.22'),F(135)
assert 18*G+Q/9+a.hi*(root(G*Q)+F(1,10**12))-2*n.lo < 35
A=H=K=F(0)
for j in range(N):
    l,r = F(j,N),F(j+1,N)
    k=((l+r)/2)**2
    y=9*k-beta
    w=root(y*y+y*F('3.5')/3+Q/36+4*a2*k*G/3,10**7)+F(1,2)
    t=2*w*(Z-F('1.45'))/35
    assert 0<t<64 and w>beta
    z=up(F('1.45')+35/(2*w)*(1-down((1-t/64)**64)))
    d=down(4*w/((w+y)**2+(w+y)*z/3+Q/36+4*a2*k*G/3),10**8)
    c=w-beta
    f=(2*d-d*d*(c*c+c*z/3+Q/36)/(4*w),
       -d*d*(18*c+3*z+4*a2*G/3)/(4*w),-d*d*81/(4*w))
    m=[(r**p-l**p)/p for p in (3,5,7,9,11)]
    assert f[0]+f[1]*r**2+f[2]*r**4>0
    A+=down(4*pi.lo*sum(x*y for x,y in zip(f,m)))
    H+=down(4*pi.lo*sum(x*y for x,y in zip(f,m[1:])))
    K+=down(4*pi.lo*sum(x*(y-z0) for x,y,z0 in zip(f,m[1:],m[2:])))
print("A, G, G-L2 >=", *(down(x,10**6) for x in [A,H,K]))
assert A>F('.85060') and H>F('.39945') and K>F('.14544')
assert 18*a.lo>F('5.6') and F(3,2)*a.hi<F('.468') and n.hi<F('4.189')
j = F(11,5)
d = 9 + F('5.6')*j/6 + j*j/12
k = F('.468') + j/6
A,G,K = F('1.404'),F('.399'),F('.14')
assert A/9 < beta + j*j/12
r0 = (F('5.6')*G)**2/(A-F('.85'))
assert F(1,18)-k*k/(4*d) > 0
val = d*G-F('4.189')-beta*A + A*A/18 - j*j*(A-K)/12 + r0*(F(1,18)-k*k/(4*d))
print("three times the secant curvature >",down(val,10**6))
assert val>F('.017')

from sympy import symbols, expand, diff
x,y,u,v,aa,bb = symbols('x y u v a b')
def sec(x,y):
    return ((x+y)/2)**2+(x-y)**2/12
assert expand(sec(x,y)*(x-y)-(x**3-y**3)/3) == 0
assert expand(sec(x,y)/6-(x*x+y*y)/12+(x-y)**2/36) == 0
assert expand(diff(sec(x+u,y+u)/6,u,2)-F(1,3)) == 0
assert expand(2*j*(aa-bb+2*u*(v-y))/36 -2*(-j/6)*(-(aa-bb+2*u*(v-y))/6)) == 0
print("PASS: exact secant, trace, retained kinetic direction and positive margin")
