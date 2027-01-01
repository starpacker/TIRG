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
A=H=gg=F(0)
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
    gg+=up(4*pi.hi*d*m[1])
    A+=down(4*pi.lo*sum(x*y for x,y in zip(f,m)))
    H+=down(4*pi.lo*sum(x*y for x,y in zip(f,m[1:])))
print("score A,H >=",down(A,10**6),down(H,10**6))
assert A>F('.84') and H>F('.395')
assert F(1,18)+F(1,12)-(F(3,2)**2*a2)/(4*9)>F('.132')
g=F('.395')
assert 9*g-n.hi-beta*F('1.42')+F('.132')*(F('5.6')*g)**2/(F('1.42')-F('.84')) > F('.14')
print("shared-state margin > .14")
print("gradient shell sum",up(gg,10**6))
assert gg < F('.5')
c=M=F('.066')
assert 9*c/6>a2 and c*c/(1-c)**3<F('.075')**2
assert a.hi*(F(1,2)+1/root(1-c))<F('.48')
loss = F('.075')/12 + F('.48')**2/36
assert F(1,18)+F(1,12)-loss>F('.126')
assert (F(1,2)-4*loss)*F('5.6')*g>2*a.hi*F('.5')
assert (F(1,2)-4*loss)*F('.84')>beta
assert 9*g-n.hi-beta*F('1.42')+F('.126')*(F('5.6')*g)**2/(F('1.42')-F('.84'))>F('.08')
print("integrated response margin > .08")

# Exact scalar polynomial checks for the shared-state secant and its average.
# The inner products below are formal independent variables. The identities
# do not assume any Gaussian distribution or any additional dynamics.
from itertools import product
for q0,q1,A,C3,G,QY,Ck,bb in product([F(-2,3),F(5,4)],repeat=8):
    if q0==q1:
        continue
    aa=F(3,10)
    nn=F(19,5)
    def f(q):
        return beta*q-(q**3+3*q*A+C3)/18+aa*G
    lam=A/6-beta+(q1*q1+q1*q0+q0*q0)/18
    assert f(q1)-f(q0)==-(q1-q0)*lam
    m=(q1+q0)/2
    def energy(q):
        return -9*G+beta*A-(QY+3*q*C3+3*q*q*A)/18+aa*Ck/2
    def grad_sq(q):
        return (bb+4*q*C3+4*q*q*A)/36
    def curv(q):
        return (beta-(q*q+A)/6)**2-(q*f(q)+energy(q)+nn)/3+grad_sq(q)-2*aa*(Ck+2*q*G)/6
    dif=-(beta-(q1*q1+A)/6)*lam-m*f(q0)/3+grad_sq(m)-2*aa*(Ck+2*m*G)/6-((energy(q0)+energy(q1))/2+nn)/3
    # Boole's quadrature integrates the degree-four polynomial exactly.
    nodes=[q0+(q1-q0)*i/4 for i in range(5)]
    assert dif==sum(k*curv(x) for k,x in zip([7,32,12,32,7],nodes))/90
print("exact scalar secant and integrated curvature identities verified")
