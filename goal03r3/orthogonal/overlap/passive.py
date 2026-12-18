"""Lower bound on accepted overlap of two exact passive proposals 2*a27 apart."""
from mpmath import iv
from math import factorial
from itertools import product
iv.dps=48
R=iv.mpf
S=iv.sqrt
n=123
h=R('.001')
s=S(2*h)
offset=R('2.28')/R('2.68')*(1-R('.99732')**27)
Q=[1+9*sum(i*i for i in x) for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9]
q=max(Q)
assert (len(Q),q,sum(Q),sum(i*i for i in Q))==(n,82,6495,408471)
C4=R(45)**R('.25')
J=sum(R(1)/i**2 for i in Q)**R('.25')
def tails(r):
    # Even Taylor partial sum majorizes exp(-x) for x>=0.
    return (1-S(2/iv.pi)*sum((-1)**j*r**(2*j+1)/((2*j+1)*2**j*factorial(j)) for j in range(25))).a

def bound(y='5.6',gamma=275,show=False):
    y,g=R(y),R(gamma)
    assert y>=4 and g>n
    nu=h*(S(q*g)+C4*y**3/6)
    ell=y+C4*nu
    a=q+S(45)*ell**2/2
    assert h*a<1
    v=J*C4*nu/S(R(8))
    lam=1+v*v/2+v*S(1+v*v/4)
    d=(2-h*a)/4-y*C4*nu*J**2/12
    assert d>0
    tr=sum(i*i for i in Q)+sum(Q)*y**2+n*ell**4/4
    hit=iv.exp((n-g)/2)*(g/n)**(R(n)/2)+iv.exp(R('.3')*y**2-y**4/24)/R('.54')
    r=offset/s
    common=tails(r)
    assert common>0
    shifted=r*(1+ell**2/2+h*a*(1+y**2/2))
    second=tr+shifted**2
    core=h*h*second/2+s*nu*shifted/2+h*a*lam/(16*d)
    B=nu/h
    rem=S(3*h*h*n**2*y**2+15*s**6*n**3/36)
    dot=g+q*nu**2+ell**4/6
    r1=S((h*n*dot)**2+2*n*h**2*(C4*B*ell)**2+15*s**6*n*n*B*B/36)
    grad=h*(2*(r1+s*S(second)*rem)/S(common)+rem**2/common)/4
    T1=s**3*S(15)*n*y/12
    T2=s**2*S((n*h*(g+y**4/6))**2+2*n*(C4*y*nu)**2)/4
    T3=s*y*S(n)*C4*nu*nu/4
    trap=(T2+(T1+T3)/S(R(2)))/S(common)
    price=core+grad+2*trap
    rho=common*iv.exp(-price)
    if show:
        print('a27, r, common',[float(z.mid) for z in (offset,r,common)])
        print('quadratic, shift, linear, gradient, both trapezoids',[float(z.b) for z in (h*h*second/2,s*nu*shifted/2,h*a*lam/(16*d),grad,2*trap)])
        print('accepted overlap lower, marginal bad mass upper',rho.a,hit.b)
    return rho.a,hit.b

if __name__=='__main__':
    assert __debug__
    print('radius, gamma, overlap, 1/overlap, bad, bad loss for g=5 n=48')
    for gamma in range(235,315,5):
        j=(R(gamma-235)/80)+5
        rho,eps=bound(j,gamma)
        print(float(j.mid),gamma,*[float(x.mid) for x in (rho,1/rho,eps,2*48**2*25*rho*eps/(1-rho))])
    bound(show=True)
