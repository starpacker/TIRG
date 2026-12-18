"""Synthetic checks only. Does not load any 053 rows."""
from factors import *
from fractions import Fraction as F
from mpmath import mp
def check():
    mp.dps=70
    c=24
    for v in (1000,2000,4000,30000,49000):
        for x,y in ((1000,500),(50000,200),(80000,30000),(100000,100000),(50000,11000),(100000,0)):
            f=(1<<123)
            a=x*(1<<128)*16//10**6
            b=y*(1<<128)*16//10**6
            q0,q1=2**38,2**39
            cap=F(c,1000);s0=F(f*8,1<<128)
            top=extra(c,f,q1,v)
            for broad,fine in ((False,False),(True,False),(True,True)):
                val=factor(c,f,q0,q1,v,a,b,broad,fine)
                for r in (F(1,4),F(3,8),F(1,2)):
                    A=min(F(99,100),max(0,(r*F(v,10**6)/cap-s0*F(99,100))/(1-s0)))
                    D0=(F(99,100)-A)*s0
                    def upper(x):return min(D0,F(628*x,10**9)*r/cap)
                    u=upper(x);z=upper(y)
                    z=A+(u if broad else 0)/s0-8*((u-z) if fine else 0)/s0
                    truth=mp.log(1-mp.mpf(z.numerator)/z.denominator)
                    assert val<=truth*10**13+mp.mpf('1e-30')
                    assert val> -5*10**13
    for num,den in ((1,100),(199,100),(44,21),(557,111),(7999999,1000000),(1,1),(2**100,2**100+1)):
        exact=mp.log(mp.mpf(num)/den)
        lo=loglo(num,den)
        assert 0<=exact*10**13-lo<2
    print('synthetic top-up, endpoint envelope and integer logarithm checks passed')
if __name__=='__main__':check()
