"""Single complex power, readout and spectral jump prices. Deterministic only."""
from pathlib import Path
from itertools import product
from collections import defaultdict
from math import factorial as fact
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'increment'))
from bound import R,iv,gnorm,sqrt,h

def covariance():
    # research023/independent.py, covariance part, integer upper units.
    grid=10**15
    ceil=lambda x,y:(x+y-1)//y
    K={z:1+9*sum(i*i for i in z) for z in product(range(-3,4),repeat=3) if sum(i*i for i in z)<=9}
    assert len(K)==123
    pair=defaultdict(int)
    for i,j in product(K,repeat=2):
        pair[tuple(x+y for x,y in zip(i,j))]+=ceil(grid,K[i]*K[j])
    d={i:grid for i in K}
    for _ in range(5):
        high=sum(ceil(d[i],K[i]) for i in K)
        low=sum(2*grid**2//(2*q*grid+high) for q in K.values())
        result={}
        for i,q in K.items():
            conv=sum(ceil(d[j]*pair[tuple(x-y for x,y in zip(i,j))],grid*K[j]) for j in K)
            den=2*q*grid+low
            result[i]=min(d[i],ceil(2*q*grid**2,den)+ceil(2*q*grid**2*conv,3*den**2))
        d=result
    assert sum(ceil(d[i],K[i]) for i in K)<336944*10**10
    assert all(d[i]<86388411*10**7 for i in K if K[i]==10)
    return R('.086388411')

def radial():
    # Integrals of r**(2k+1) exp(-10r^2-1.05r), with alternating Taylor guards.
    c=R('1.05')
    m=[iv.sqrt(iv.pi/10)/2,R('.05')]
    for n in range(2,56):
        m.append((n-1)*m[n-2]/20)
    def integral(k):
        s=sum((-c)**j*m[2*k+1+j]/fact(j) for j in range(42))
        return R([s.a,(s+c**42*m[2*k+43]/fact(42)).b])
    z=integral(0)
    return [integral(k)/z for k in range(7)]

def price(verbose=False):
    hi=covariance()
    U=radial()
    assert U[1]>hi
    if verbose:print('radial powers',*[float(v.b) for v in U])
    U[1]=hi
    G=lambda p:gnorm(0,p)
    X=lambda p:U[p//2]**(R(1)/p)
    M=lambda p:X(p)+h*G(p)
    t=2*h
    # E F^k u^T Hess u, F=|X|^2.
    J=lambda k:20*U[k+1]+2*R('4.26')*sqrt(U[2*k+2])
    a2=(6+J(0))/4
    xg=sqrt((2+J(0))/4)
    lower1=1/G(2)**2
    lower2=4*lower1**2/a2
    lower=[R(1),lower1,lower2]
    # E |m|^(2k), using the linear Taylor term and Hessian norm.
    def mom(k):
        p=2*k
        # The exact linear term involves the moment of order k-1.
        return U[k]-2*h*k*k*lower[k-1]+h*h*k*(p-1)*G(p)**2*M(p)**(p-2)
    drift=h*(2*xg+h*G(4)**2)
    j1=drift**2+2*t*mom(1)+t**2
    diff=4*h*sqrt((10*U[2]+J(2))/4)+6*h*h*G(8)**2*M(8)**2
    diff+=4*t*(2*h*sqrt(a2)+h*h*G(4)**2)+2*t**2
    j2=diff**2+8*t*mom(3)+52*t**2*mom(2)+80*t**3*mom(1)+20*t**4
    def spectrum(j,v):
        assert 0<j<2*v
        return 2*v*(1-(1-j/(2*v))**16)
    var=U[2]-lower1**2
    v2=U[4]-lower2**2
    a=spectrum(j1,var)
    b=spectrum(j2,v2)
    q,r=R('.162422'),R('.228682')
    assert b>(1+r*r)*a*a
    power=a+r*sqrt(b-a*a)
    noise=R('.000748')
    read=2*noise*(2*hi+(q+r)*sqrt(hi/30))+2*noise**2
    hit=R('2.638e-9')*R('4.2')**2
    total=power+read+hit
    if verbose:
        print('drift bounds',float(drift.b),float(diff.b))
        print('passive jumps, variances, lag bounds',*[float(x.b) for x in (j1,j2,var,v2,a,b)])
        print('stopped field, readout, real hit',*[float(x.b) for x in (power,read,hit)])
        print('A second upper', total.b)
    return total.b
if __name__=='__main__':
    iv.dps=47
    price(True)
