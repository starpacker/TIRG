"""Rational brackets for Gauss data and interval checks for every Bernstein and cut-cell weight."""
from protect import *
from fractions import Fraction as F
from itertools import product
import mpmath as mp
mp.iv.dps=33
iv=mp.iv
def ivf(z):
    a=F(float(z))
    return iv.mpf(a.numerator)/a.denominator
def roots(N):
    def leg(x):
        a,b=1,2*x-1
        for j in range(2,11):
            a,b=b,((2*j-1)*(2*x-1)*b-(j-1)*a)/j
        return a,b
    Y=[];W=[]
    for u,w in zip(N.u,N.w):
        a=F(float(u));d=F(1,10**15)
        assert leg(a-d)[1]*leg(a+d)[1]<0
        left,right=a-d,a+d
        for _ in range(16):
            mid=(left+right)/2
            if leg(left)[1]*leg(mid)[1]<0:right=mid
            else:left=mid
        t=iv.mpf([iv.mpf(left.numerator)/left.denominator,iv.mpf(right.numerator)/right.denominator])
        w0=4*t*(1-t)/(100*leg(t)[0]**2)
        # w = (1-x^2)/(n^2 P_{n-1}(x)^2), x in [-1,1].
        assert abs(ivf(w)/w0-1)<iv.mpf('1e-12')
        assert abs(ivf(u)-t)<iv.mpf('1e-15')
        Y.append(t);W.append(w0)
    return Y,W
def run_checks():
    N=lag.f.Nodes(10)
    u,w=roots(N)
    assert np.diff(N.u).min()>.04
    for j,t in enumerate(u):
        y=N.u[j]+(1-N.u[j])*N.u
        L=np.polynomial.legendre.legvander(2*y-1,9)@N.inv
        for r,z in enumerate(u):
            a=t+(1-t)*z
            for l,b in enumerate(u):
                x=iv.mpf(1)
                for p,q in enumerate(u):
                    if p!=l:x*=(a-q)/(b-q)
                assert abs(x-ivf(L[r,l]))<iv.mpf('1e-12')
                assert abs(x)<2
    for s in range(16):
        for j,x in enumerate(u):
            Y=[iv.mpf(1)]
            for l,v in enumerate(u):
                if l==j:continue
                a=(iv.mpf(s)/16-v)/(x-v)
                b=(iv.mpf(s+1)/16-v)/(x-v)
                m=len(Y)
                Z=[iv.mpf(0)]*(m+1)
                for k,y in enumerate(Y):
                    Z[k]=Z[k]+a*y*(m-k)/m
                    Z[k+1]=Z[k+1]+b*y*(1+k)/m
                Y=Z
            for k,q in enumerate(Y):
                assert abs(q-ivf(B[10*s+k,j]))<iv.mpf('1e-11')
    print('Gauss, shifted x-cell and Bernstein checks passed')
def condition():
    for d in (2,3):
        best=F(0)
        for K in product(range(10),repeat=3):
            v=[1487+4500*i for i in K]
            s=sum(v)-22087
            a=[q*(s-2*q)for q in v[:d]]
            assert sum(a)!=0
            best=max(best,F(sum(map(abs,a)),abs(sum(a))))
        assert best<16000
        print('quadratic condition',d,best)
if __name__=='__main__':
    condition()
    run_checks()
