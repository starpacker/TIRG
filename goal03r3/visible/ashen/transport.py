"""Propagate true one-step residuals only through a clipped auxiliary kernel.
Prices C^2 for the leftover TV distance, using static passive survival.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from mpmath import iv
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[2]/'goal03r18'))
from clock import probability
iv.dps=40
R=iv.mpf
sq=iv.sqrt
def rr(t):
    x=F(t)
    return R(x.numerator)/x.denominator
@lru_cache(None)
def active():
    grid=list(range(30,111))+list(range(112,181,2))+list(range(185,301,5))+list(range(310,1401,10))
    p=[probability(F(k,100)) for k in grid]
    assert p[-1]<F('4.3e-51') and grid[-1]==1400 and p[0]<F('.001')
    return grid,[sq(-iv.log(rr(x))) for x in p]
def schedules():
    # Fixed schedules, x=64A. Entries are integer cents of cap D.
    for k in range(32,77,4):yield str(k),[k]*47
    for k in range(31,68,4):
        yield str(k)+'plus',[k+(i+1)//3 for i in range(47)]
@lru_cache(None)
def split(k):
    grid,p=active()
    assert k in grid
    a=grid.index(k)
    levels=[(sq(R(j))-sq(R(k)))**2/6400 for j in grid[a:]]
    return list(zip(p[a:],(y-x for x,y in zip(levels,levels[1:]))))
@lru_cache(None)
def local(k,m):
    # m is an upper bound on the previous cumulative action, in 1/6400 units.
    t=sq(R(m)/6400)
    def weight(q):
        assert q>t
        return iv.exp(-(q-t)**2)
    return R('1e-18')+sum(inc*weight(q) for q,inc in split(k))
def transport(levels):
    assert len(levels)==47 and max(levels)<=100
    cum=0
    S=R(1);C2=R(0)
    for j,d in enumerate(levels):
        # Rounding the accumulated cap upwards makes the prices reusable.
        t=0 if cum==0 else (cum+159)//160*160
        C2+=(47-j)*local(d,t)/2
        cum+=d
        S+=iv.exp(R(cum)/3200)
    return S.b,C2.b
def check():
    # Far tail by passive eighth action moment and likelihood L4.
    # E_pi |X|^32 <= exp(2.172)*153^16 by bare standard chi domination.
    b=R('.001')/4*R('.02')**2*81**2*123
    assert max(max(v) for k,v in schedules())<=82
    m8=b**8*iv.exp(R('2.172'))*153**16
    fee=iv.exp(3)*m8**R('.125')*R('4.3e-51')**R('.625')
    assert fee<R('1e-18')
    print('far fee',fee.b)
    from quote import transport as table
    assert len(table)==10
    for k,s,c in table:
        name=str(k)+'plus'
        a,h=transport(dict(schedules())[name])
        print(name, *(float(x.b) for x in (a,h,sq(h))),flush=True)
        assert a<R(s)/1000 and h<(R(c)/10**6)**2
if __name__=='__main__':check()
