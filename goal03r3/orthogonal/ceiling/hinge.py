"""A pointwise lower envelope for the H(.9) even likelihood. No new events."""
from fractions import Fraction as F
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'powerloss'))
from single import W,R,sqrt,iv
from window_action import hyper,rr,prices
from radii import z,delta,D
iv.dps=44
def growth():
    d=1-z/2
    a=d+z*z/8
    b=-(d*d/4+a/12-d/3)
    c=d/24-R(1)/36
    assert b>0 and c>0 and d>0
    return sqrt(a*a-4*b**3/(27*c*c)).a
def frontier(N):
    # Integrate the tabulated stop-loss upper by linear interpolation.
    rows,_=prices()
    assert rows[-1][0]==F('.225')
    coeff=growth()
    err=sqrt(hyper(D)[0])*(N+delta)
    tail=F(0)
    for (x,s),(y,v) in reversed(list(zip(rows,rows[1:]))):
        tail+=(y-x)*(s+v)
        k=coeff*iv.exp(-rr(x))
        yield k.a,(err+k*sqrt(rr(tail))).b,x
def check(even,odd):
    N=W.M.C.n48(F(even),F(odd),False)
    print('N and T4 pointwise factor',N,growth())
    out=list(frontier(N))
    for threshold in (92,93,94):
        s,k,x=min((s,k,x) for k,s,x in out if k>R(threshold)/100)
        print('threshold, k, shortfall radius, t',threshold,float(k),float(s),float(x))
        if threshold==94:assert s<R('.024551')
    W.M.rebase.guard()
if __name__=='__main__':check(*sys.argv[1:])
