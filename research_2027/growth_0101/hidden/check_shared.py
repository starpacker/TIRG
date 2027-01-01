"""Verify the .234 low-Z thermal score test and curvature margin."""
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
A=H=F(0)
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
    m=[(r**p-l**p)/p for p in (3,5,7,9)]
    assert f[0]+f[1]*r**2+f[2]*r**4>0
    A+=down(4*pi.lo*sum(x*y for x,y in zip(f,m)))
    H+=down(4*pi.lo*sum(x*y for x,y in zip(f,m[1:])))
print("score A,H >=",down(A,10**6),down(H,10**6))
assert A>F('.84') and H>F('.395')
assert F(1,18)+F(1,12)-(F(3,2)**2*a2)/(4*9)>F('.132')
g=F('.395')
assert 9*g-n.hi-beta*F('1.42')+F('.132')*(F('5.6')*g)**2/(F('1.42')-F('.84')) > F('.14')
print("shared-state margin > .14")
