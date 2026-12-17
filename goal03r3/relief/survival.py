"""Check all 366 upper tails in one direction, with independent integer accounting."""
from fractions import Fraction as F
from mpmath import iv
from math import ceil,log,log1p
import numpy as np
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
def upper(p,n):
    assert 0<=p<1
    z=float(p)
    def fee(y):
        return (z*log(z/y) if z else 0)+(1-z)*(log1p(-z)-log1p(-y))
    l,r=z,1.
    for _ in range(55):
        q=(l+r)/2
        if fee(q)*n<15:l=q
        else:r=q
    hi=F(ceil(r*10**12)+3,10**12)
    a,b=rr(p),rr(hi)
    assert p<hi<1
    cert=(1-a)*iv.log((1-a)/(1-b))
    if p:cert+=a*iv.log(a/b)
    assert n*cert>15
    return hi

def load():
    import rows
    rows.frozen()
    iv.dps=43
    assert 366*iv.exp(-15)<R('.000112')
    with np.load(home/'law.npz') as z:
        hist=z['hist']
        assert np.array_equal(z['j'],np.arange(256))
        assert hist.dtype==np.int64 and hist.shape==(256,367) and hist.min()>=0
        assert len(set(z['sha']))==256 and all(len(v)==64 for v in z['sha'])
        assert all(sum(map(int,k))<2*rows.scale*rows.block for k in hist)
        assert rows.block==65536 and rows.scale==2**34
        assert 2*rows.scale*rows.block*256<2**63
        sums=hist.sum(0)[::-1].cumsum()[::-1]
        print('normalizer check, highest trial',sums[0]/rows.scale/2**24,z['mx'].max())
    assert (np.diff(sums)<=0).all()
    # lower denominator verified in profile/range_price.py
    M=10**11
    S=[M]
    for h in sums[1:]:
        p=upper(F(int(h),rows.scale*2**24)/F('1.72'),2**24)
        S.append(min(S[-1],ceil(p*M*F('1.72')/F('.616677'))))
    ans=np.array(S[:-1],np.int64)-np.array(S[1:-1]+[0],np.int64)
    assert min(ans)>=0 and ans.sum()==M
    print('paid probability ceilings',[(int(k),v/M) for k,v in zip(rows.thresholds,S[1:]) if k in (100,150,200,250,300,350,400,500,1000)])
    return rows.thresholds,ans,M
if __name__=='__main__':load()
