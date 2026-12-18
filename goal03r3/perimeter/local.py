"""Combine new scalar order statistics with existing conditional instrument thresholds."""
from scan import verify,n,blocks,ranks,receipt
import scan
import sys
from tangent import root
from pathlib import Path
assert Path(scan.__file__).resolve()==root/'perimeter/scan.py'
from fractions import Fraction as F
from scipy.special import betaincinv,ndtri
from math import exp,floor
from mpmath import iv
sys.path.insert(0,str(root/'pupil/audit'))
import m_shift
from m_shift import sf,T
R=iv.mpf
def r(v):return R(v.numerator)/v.denominator
def hit(k):
    N=n*blocks
    assert N==2**22
    iv.dps=48
    # Floating proposals are accepted only after interval verification.
    p=F(floor(betaincinv(k,N+1-k,1-exp(-14))*10**12)+3,10**12)
    t=(1-r(p))**N
    total=t
    for j in range(1,k):
        t*=r(p/(1-p))*R(N+1-j)/j
        total+=t
    assert total<iv.exp(-14)
    q=F(floor(-ndtri(float(p))*10**6)-1,10**6)
    assert T.qfun(q)[0]>p and 0<q<5
    print('upper order probability, base distance',k,float(p),float(q))
    return q
def new():
    assert __debug__
    verify()
    v=receipt()
    assert v.shape==(len(ranks),37)
    assert R(111)*iv.exp(-14)<R('.00009231')
    out=[]
    for k,row in zip(ranks,v):
        q=hit(k)
        for j,c in enumerate(row):
            a=sf.reach(q,j/8)
            out.append((F(int(c),10**8),T.qfun(a)[1]))
    return out
def updated(top,bulk):
    prev=m_shift.curve(top,bulk)
    return T.monotone(prev+new())
def tails():
    from heat_profile import certify
    certify()
    original=sf.curve
    try:
        sf.curve=updated
        out=sf.tails(True,True)
    finally:sf.curve=original
    return out
if __name__=='__main__':print('both squared residual tails',*map(float,tails()))
