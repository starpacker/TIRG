"""Scalar interval test for the symmetry correction to the Gaussian perimeter."""
from pathlib import Path
import sys
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'clock'))
import normal as N
from mpmath import iv
R=iv.mpf
@lru_cache(None)
def ratio(i):
    x=R(i)/1000
    p=N.cdf(i*(N.step//1000))
    return p,iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def certify():
    iv.dps=50
    c=R(11)/5
    assert R(4)*iv.log(R(18))+3<R('.046')*18**2
    for start,stop,stride in [(0,700,10),(700,2000,5),(2000,6000,10),(6000,18000,20)]:
        margin=999.
        for i in range(start,stop,stride):
            x,y=R(i)/1000,R(i+stride)/1000
            p0,phi0=ratio(i)
            p1,phi1=ratio(i+stride)
            D=38+c*x*x
            if start==0:
                A=iv.sqrt(2*p0*(1-p0))/phi1+y
                fee=4*A*A
            else:
                # I/p is increasing. Inverse of r-log(1+r) has a
                # monotone fixed-point iteration from the stated upper bound.
                m=phi0/p0
                K=-2*iv.log(p1)
                r=K+iv.log(2+2*K)
                for _ in range(8):r=K+iv.log(1+r)
                A=r/m
                B=x-2*c*y/D+m/r
                assert B>0
                # If the bound at u=1/2 crosses zero, stop and inspect.
                assert A>B/2
                fee=max((2*A*A).b,(4*(A-B/2)**2).b)
            rem=D-fee
            assert rem>0,(x,rem)
            margin=min(margin,float(rem.a))
        print('z range, interval count, min slack',start/1000,stop/1000,(stop-start)//stride,margin)
    print('z >= 18, squared coefficient excess',float((c-2*R('1.046')**2).a))
if __name__=='__main__':certify()
