"""Correct Gibbs law. Re-prove numerical angular and static tail premises without 053."""
from pathlib import Path
from fractions import Fraction as F
import csv,math,hashlib
from functools import lru_cache
from mpmath import iv
import numpy as np
import draw
here=Path(__file__).resolve().parent
base=here.parents[1]
R=iv.mpf
def rr(x):
    return R(x.numerator)/x.denominator
def check(k,n,p):
    assert 0<=k<=n and 0<p<=1
    if p==1:return R('inf')
    assert n*p>k
    v=rr(p)
    d=(n-k)*iv.log((1-R(k)/n)/(1-v))
    if k:d+=k*iv.log(R(k)/n/v)
    assert d>17,(k,n,p,d)
    return d
@lru_cache(None)
def bound(k,n):
    if k==n:return F(1)
    a=k/n
    def fee(x):
        d=(n-k)*(math.log1p(-a)-math.log1p(-x))
        return d+k*math.log(a/x) if k else d
    lo,hi=a,1.
    for _ in range(51):
        x=(lo+hi)/2
        if x==1 or fee(x)>17:hi=x
        else:lo=x
    p=min(F(1),F(math.ceil(hi*10**12)+3,10**12))
    check(k,n,p)
    return p
@lru_cache(None)
def raw(m):
    draw.frozen()
    assert m in (128,512)
    with np.load(here/f'fields_{m}.npz') as z:
        assert np.array_equal(z['j'],np.arange(m))
        assert z['gap'].min()>1e-12 and len(set(z['sha']))==m
        assert all(len(x)==64 for x in z['sha'])
        assert (z['total']>=16384).all()
        a={}
        for name,count in (('T',801),('D',2801),('W',2801)):
            b=z[name]
            assert b.shape==(m,count) and b.dtype==np.int64
            assert b.min()>=0 and b.max()<=16384 and np.all(np.diff(b,axis=1)<=0)
            a[name]=b.sum(0)
        assert np.all(a['W']>=a['D'])
        a.update(n=m*16384,mean=F(sum(map(int,z['upper_mean'])),10**10*m*16384),gap=z['gap'].min(),sha=z['sha'])
        return a
@lru_cache(None)
def angular(verbose=False):
    old=iv.dps;iv.dps=48
    try:
        assert 12808*iv.exp(-17)<R('.000531')
        u=raw(128)
        n=u['n']
        data=list(csv.reader((base/'research132/counts.csv').open()))
        assert [int(i) for i,_,_ in data]==list(range(100,181))
        rows=[]
        for j,(i,k,v) in enumerate(data):
            # Legacy figures used ONLY as deterministic target numbers.
            # cone.upper starts strictly above these decimals or at one.
            p=F(v) if v!='nan' else F(1)
            if p==1:assert int(k)==393216
            else:assert F(int(float(v)*10**8)+1,10**8)>p
            hits=int(u['T'][10*j])
            d=check(hits,n,p)
            b=bound(hits,n)
            assert b<=p
            if verbose:print('angle',i,hits,float(b),float(p),float(d.a))
            rows.append((float(d.a),i))
        W=int(u['W'][3840-1200])
        d=check(W,n,F('.000031'))
        if verbose:
            print('minimum finite Chernoff exponent/angle',min(rows))
            print('054 upper at .006, count, verified probability, exponent for .000031',W,float(bound(W,n)),d.a)
            print('mean upper sample, smallest margin',float(u['mean']),u['gap'])
        return True
    finally:iv.dps=old
if __name__=='__main__':angular(True)
