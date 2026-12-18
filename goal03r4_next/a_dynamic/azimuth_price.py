"""Uniform relative quadrature tariff for a hidden azimuth, including tiny rejection."""
from azimuth import arc,Q,H,iv,R,real,factorial
from math import ceil
from pathlib import Path
iv.dps=90
here=Path(__file__).resolve().parent
def compare():
    n=210
    # T_{n-k}(-y)/T_n(-y). The small-y proof uses a direct factorial bound.
    cut=Q(n,4)
    z=iv.exp(real(cut))*real(cut**n/factorial(n))
    print('small-y exponential reference',z.b)
    assert z<1
    for k in range(1,n+1):
        assert 1+4**k<=8**k
        assert Q(n+1,n+1-k)<=2**k
    print('derivative comparisons',n)
def bound(theta,degree):
    D=theta
    m=ceil(Q(22,7)*(12+D/3))
    t=iv.pi/m
    assert 12*t<1 and 4*t*real(D)/(1-12*t)<12
    eps=4*iv.exp(15)/(3*4**(degree+1))
    print('arc count, degree, relative tail',m+6,degree,eps.b)
    assert eps<R('1e-24')
    return eps
def tariff(eps):
    # Reserve one additional eps of relative arithmetic error, per operator.
    delta=2*eps
    tau=64*delta/(1-delta)
    a=iv.exp(tau)-1
    assert tau<R('2e-22')
    print('relative path epsilon',a.b)
    # At an optimal test, q |exp(s)-1| <= |p-q|. For upper variation
    # approximate norms may be used through their sandwich by true norms.
    for I in (R('.00235'),R('.00690'),R(123)):
        t=iv.sqrt(2*I)
        first=a*(I+2*t)
        # |p'-q'| <= |p-q|+a*(p+q)
        second=a*(I+2*t+4*a)/(1-a)
        assert first<second
        print('prior endpoint, two-sided J transfer',I.b,second.b)
        assert second<R('3e-20')
def size(pol):
    return sum(j*(abs(a)+abs(b)) for j,(a,b) in enumerate(zip(pol[1::2],pol[2::2]),1))
def main():
    assert __debug__
    compare()
    x,y,(d,r,s,t),A,B,c=arc()
    costs=[size(k) for k in (d,r,s,t,[p-q for p,q in zip(d,r)])]
    print('exact fixture bandwidth costs',*[float(a) for a in costs])
    D=max(costs[0:2])+8*max(costs[2:4])+costs[4]
    e=bound(D,50)
    tariff(e)
if __name__=='__main__':main()
