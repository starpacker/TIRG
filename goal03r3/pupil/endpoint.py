"""Composition in exact rational arithmetic after the separate interval reductions."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import argparse
import sys
from fractions import Fraction as F
from math import isqrt
from hashlib import sha256
import numpy as np
import tailprice as L
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'weakdual'/'spectrum'))
import check
def sqrtupper(x,places=12):
    assert x>=0 and isinstance(x,F)
    n=10**places
    a=isqrt((x.numerator*n*n)//x.denominator)
    r=F(a+(a*a*x.denominator<x.numerator*n*n),n)
    assert r*r>=x
    return r
def frozen():
    for name in ('freeze.sha256','centers.sha256'):
        for line in (here/name).read_text().splitlines():
            digest,path=line.split()
            f=here/path
            d=f.read_bytes()
            if f.suffix not in ('.npz','.npy'):d=d.replace(b'\r\n',b'\n')
            assert sha256(d).hexdigest()==digest,path
def audits():
    frozen()
    with np.load(here/'main.npz') as z:
        assert len(set(z['sha']))==len(z['sha'])==128
        assert all(len(str(x))==64 for x in z['sha'])
        assert z['lo'].dtype==np.int64 and z['lo'].shape==(128,6)
        assert all(abs(int(x))<2**44*10*32768 for x in z['lo'].ravel())
        assert (z['j']==np.arange(128)).all()
    assert check.verify(verbose=True)
def endpoint(even,odd,back,strict=True):
    assert F(even)>=0 and F(odd)>=0
    # uniform T4 input RMS before switching to capped Gaussian shift
    q=(F(even)+F('5.126e-6'),F(odd)+F('6.847e-6'))
    e,o,u=back
    assert e>=0 and o>=0
    cross=sqrtupper(check.squared((q[0]**2,q[1]**2),(e,o)))
    fee=F('.106401')
    second=F('.006742437')
    signed=-u-cross-fee
    print('A backward micro^2, signed upper micro',float(e),float(o),float(u))
    print('T4 after cap, cross micro, fee micro',*map(float,(*q,cross,fee)))
    if strict:assert u<0 and signed>0
    mu=max(F(0),signed)*F('1e-6')
    kl=2*mu**2/second
    print('A observable mean lower, second upper, KL lower',*map(float,[mu,second,kl]))
    return mu,second,kl
def run(levels,extras,verbose=True):
    audits()
    rows=[]
    import retest
    if 256 in levels and 512 in levels:
        with np.load(here/'tails_256.npz') as a,np.load(here/'tails_512.npz') as b:
            assert np.array_equal(a['sha'],b['sha'][:256])
            assert (b['top']>=a['top']).all()
    import tiles
    for last in levels:
        top,idx,t,s=L.checked(last)
        assert np.array_equal(t,tiles.t) and np.array_equal(s,tiles.scale)
        rows.append((str(last),top,L.probs(last,t,s)))
        if last in extras:
            data=retest.table(last)
            assert data
            rows.append((str(last)+'x64',retest.ceiling(last,top,idx,data),L.probs(last,t,s,True)))
    return L.calculate(rows,verbose)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--levels',nargs='+',type=int,default=[256,512])
    p.add_argument('--extras',nargs='+',type=int,default=[])
    p.add_argument('--sensitivity',nargs=2,metavar=('EVEN','ODD'))
    p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    if a.selftest:
        frozen()
        check.verify(verbose=True)
        u,m,kl=endpoint('.00015','.00026',(F('4'),F('.8836'),F('-9.0')))
        assert kl>F('1e-8')
        print('algebraic test only, no data claim')
    else:
        v=run(a.levels,a.extras)
        if a.sensitivity:
            print('sensitivity only, unverified inputs',a.sensitivity)
            endpoint(*a.sensitivity,v,strict=False)
        else:
            sys.path.insert(0,str(here.parent/'weakdual'))
            import certificate
            assert Path(certificate.__file__).resolve()==here.parent/'weakdual/certificate.py'
            o,e=certificate.joint()
            endpoint(e,o,v)
