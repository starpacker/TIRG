"""Independent integer receipts and risk checks. Does not initiate integration.
--blocks re-aggregates all original temporary order-statistic blocks.
--full also checks transfer normal brackets and all kernel test rows.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from tempfile import gettempdir
import sys
import numpy as np
from mpmath import iv,mp
here=Path(__file__).resolve().parent
root=Path(gettempdir())/'tirg_weakdual_01'
ranks=np.array([1,2,4,8,16,32,64,128])
cols=1001
def digest(s):
    assert isinstance(s,str) and len(s)==64 and s==s.lower()
    assert int(s,16)>0
    return s
def risk():
    iv.dps=45
    risk=(952+49)*8*iv.exp(-17)+2*iv.exp(-9)+952*8*iv.exp(-18)+32*iv.exp(-13)
    assert risk<iv.mpf('.000767')
    print('joint risk increment',risk.b,flush=True)
def sources():
    n=0
    for file in ('freeze.sha256','arith.sha256'):
        for row in (here/file).read_text(encoding='utf-8-sig').splitlines():
            if not row.strip():continue
            wanted,name=row.split()
            if name=='center.py' and file=='freeze.sha256':name='center.frozen'
            path=next(p/name for p in (here,here.parent/'bridge',here.parent/'adjoint',here.parent/'duality') if (p/name).is_file())
            raw=path.read_bytes()
            lf=raw.replace(b'\r\n',b'\n')
            # Six frozen files have a CR only in the final line terminator.
            variants=[raw,lf,lf.replace(b'\n',b'\r\n')]
            if lf.endswith(b'\n'):variants.append(lf[:-1]+b'\r\n')
            assert any(sha256(x).hexdigest().upper()==wanted for x in variants),name
            n+=1
    print('historical and amended inputs matched',n)

def tails(blocks):
    levels=()
    old=[]
    for name in ('upper','supplement'):
        path=here/(name+'.npz')
        if name=='supplement' and not path.exists():break
        with np.load(path) as z:
            levels=z['top']
            assert levels.shape==(8,cols) and np.isfinite(levels).all()
            assert (levels>=0).all() and (np.diff(levels,axis=0)<=0).all()
            hashes=list(map(digest,z['sha']))
            assert len(set(hashes))==len(hashes)==256
            if old:
                assert (levels<=before).all()
                assert np.array_equal(levels[:,-49:],before[:,-49:])
                print('supplemented blocks',[i for i in range(256) if old[i]!=hashes[i]])
            print(name,'block SHA list digest',sha256(''.join(hashes).encode('ascii')).hexdigest(),flush=True)
        if blocks:
            data=np.empty((0,cols))
            for i,key in enumerate(hashes):
                sub=old and old[i]!=key
                source='supp' if sub else 'tail'
                with np.load(root/(source+'_%03d.npz'%i)) as part:
                    assert part['j']==i and key==str(part['sha'])
                    t=part['top']
                    assert t.shape==(128,cols) and (np.diff(t,axis=0)>=0).all() and np.isfinite(t).all()
                    if sub:
                        assert len(set(part['rows']))==len(set(map(digest,part['directions'])))==len(part['rows'])
                        with np.load(root/('tail_%03d.npz'%i)) as z:assert (t<=z['top']).all()
                    data=np.vstack((data,t))
                    data.partition(len(data)-128,axis=0)
                    data=data[-128:].copy()
            assert np.array_equal(np.sort(data,axis=0)[-ranks],levels)
            print(name,'reconstructed from checkpoint files, 8008 levels match',flush=True)
        old=hashes
        before=levels

def scores(blocks):
    n=65536;scale=2**46
    with np.load(here/'main.npz') as z:
        assert np.array_equal(z['part'],np.arange(64)) and z['lo'].shape==(64,2)
        keys=list(map(digest,z['sha']))
        assert len(set(keys))==64 and all(np.isfinite(z[k]).all() for k in ('avg','mn','mx','ms'))
        lower=[0,0]
        for j in range(64):
            if blocks:
                with np.load(root/('main_%03d.npz'%j)) as a:
                    assert set(a.files)==set(z.files)
                    for name in a.files:assert np.array_equal(a[name],z[name][j])
            for k in (0,1):
                low,high=int(z['minlog'][j,k]),int(z['maxlog'][j,k])
                assert -11*scale<=low<=high<=11*scale
                raw=int(z['lo'][j,k])
                assert n*low<=raw<=n*high
                lower[k]+=raw
        print('main SHA list digest',sha256(''.join(keys).encode('ascii')).hexdigest())
        print('main integer sums, odd then even',*lower)
    return [(9-F(row,scale))*c*F(50,49*2**22) for row,c in zip(lower,(F(3,400),F(1,400)))]
def calibration():
    import mstat
    mp.dps=80
    n=2**20
    with np.load(here/'m_counts.npz') as z:
        counts=z['hits']
        assert counts.shape==(32,) and (np.diff(counts)<=0).all()
        assert 0<=counts[-1]<=counts[0]<=n
        print('m calibration hash',digest(str(z['sha'])))
    for j,(k,(a,p)) in enumerate(zip(counts,mstat.bounds()),4):
        assert a==F(j,100)
        if p==1:continue
        x=mp.mpf(int(k))/n
        y=mp.mpf(p.numerator)/p.denominator
        assert x<y and n*(x*mp.log(x/y) if x else 0)+n*(1-x)*mp.log((1-x)/(1-y))>13

def independent(main):
    import transport as t
    import layers
    from center import bounds
    assert bounds()==main
    assert np.array_equal(t.ranks,ranks) and t.grids.shape==(238,2)
    assert np.array_equal(np.round(8*t.grids),8*t.grids)
    mp.dps=104
    def real(x):return mp.mpf(x.numerator)/x.denominator
    verified=set()
    @lru_cache(None)
    def normal(x):
        lo,hi=t.qfun_base(x)
        true=mp.erfc(mp.mpf(x.numerator)/(x.denominator*mp.sqrt(2)))/2
        assert real(lo)<=true<=real(hi)
        verified.add(x)
        return lo,hi
    for j in (17,18):
        for r in map(int,ranks):
            p=mp.mpf(str(t.binomial(r,j)))
            total=mp.fsum(mp.binomial(2**23,i)*p**i*(1-p)**(2**23-i) for i in range(r))
            assert total<mp.exp(-j)
    # Trace the numeric brackets during the published pricing algorithm.
    t.qfun_base=t.qfun
    t.qfun=layers.qfun=normal
    try:
        with np.load(here/'upper.npz') as z:base=z['top']
        extra=None
        if (here/'supplement.npz').exists():
            with np.load(here/'supplement.npz') as z:extra=z['top']
        tail=t.costs(base,extra)
    finally:
        t.qfun=layers.qfun=t.qfun_base
        del t.qfun_base
    print('independently tested Gaussian arguments',len(verified))
    units=10**15
    out=[]
    for u,v in zip(main,tail):
        y=(max(0,u)+v)*units**2
        r=isqrt(y.numerator//y.denominator)
        if r**2<y:r+=1
        assert (r-1)**2<y<=r*r
        out.append(F(r,units))
    print('exact receipt T4 odd even',*[str(z) for z in out],flush=True)
    return out

if __name__=='__main__':
    risk();sources()
    if '--pre' not in sys.argv:
        blocks='--blocks' in sys.argv
        tails(blocks)
        main=scores(blocks)
        calibration()
        print('independent main',*[float(v) for v in main],flush=True)
        if '--full' in sys.argv:independent(main)

