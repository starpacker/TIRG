"""Independent signed-Gram check against the uncompressed generator on R=45.
No full-band assembly or random input. Includes a full R=133 state check.
"""
from pathlib import Path
import sys,json,tempfile,struct,subprocess
from itertools import product as cartesian,permutations
from fractions import Fraction as F
from math import prod,factorial as fac,isqrt,ceil
from functools import cache
from collections import Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_band'))
import assemble as a
import numpy as np
assert __debug__
G=2**40
m=F('2.974')
k=[x for x in cartesian(range(-3,4),repeat=3) if sum(i*i for i in x)<=9]
Q=[1487+4500*sum(i*i for i in x) for x in k]
assert tuple(k)==tuple(a.X)
trans=[bytes(k.index(tuple(x[i]*t for i,t in zip(p,s)))for x in k)
       for p in permutations(range(3))for s in cartesian([-1,1],repeat=3)]
def orbit(u):return {bytes(sorted(g[i] for i in u))for g in trans}
def freq(u):return sum(Q[i] for i in u)
def weight(u):
    return F(500**len(u)*prod(fac(t)for t in Counter(u).values()),
             len(orbit(u))*prod(Q[i]for i in u))
def census(R):
    cols=a.states(R)
    counts=Counter()
    for h in cols:
        o=orbit(h)
        assert min(o)==h and 0<freq(h)<500*R
        assert tuple(map(sum,zip(*(k[i]for i in h))))==(0,0,0)
        counts[freq(h)]+=len(o)*fac(len(h))//prod(fac(t)for t in Counter(h).values())
    # The i-th step of a walk always has cost at least m+9*|i|_1,
    # but no pruning is invoked in this comparison.
    states=Counter({(0,0,0,0):1});walks=Counter()
    while states:
        own=Counter()
        for (x,y,z,e),n in states.items():
            for (u,v,w),cost in zip(k,Q):
                if e+cost<500*R:own[x+u,y+v,z+w,e+cost]+=n
        for (x,y,z,e),n in own.items():
            if not (x or y or z):walks[e]+=n
        states=own
    assert counts==walks
    return dict(cutoff=R,states=len(cols),eigenvalues=len(counts),ordered=sum(counts.values()))
def price(R=45,C=F('1.02')):
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        meta=a.assemble(work,R,C)
        cols=a.states(R)
        N=len(cols)
        assert N==meta['n']
        raw={};norm=0
        row_cached={}
        for i,h in enumerate(cols):
            rate=F(freq(h),500)
            S=(R-rate)/(weight(h)*rate**2)
            # No stencil, no coefficient splitting and no prefactor cache.
            for u,x in a.column(h).items():
                if not x:continue
                if u not in row_cached:
                    q=F(freq(u),500)-R if u else R*(C-1)
                    row_cached[u]=weight(u)/q
                den=row_cached[u]
                v=F(x*G,a.B)**2*S*abs(den)
                j=isqrt(int(v))
                assert j*j<=v<(j+1)**2
                raw.setdefault(u,{})[i+1 if den<0 else -1-i]=j if x>=0 else -j
                norm+=j*j
        assert norm==meta['norm2']
        got={}
        for p in work.iterdir():
            if p.name.startswith('p'):
                for u,i,x in struct.iter_unpack('<16sqq',p.read_bytes()):
                    h=bytes(sorted([61]*u[0]+[t-1 for t in u[1:]if t]))
                    assert i not in got.setdefault(h,{})
                    got[h][i]=x
        assert got==raw
        t=sum(map(len,raw.values()))
        assert meta['entries']==t
        out=[[0]*(i+1)for i in range(N)]
        for row in raw.values():
            for a0,y in row.items():
                for b0,z in row.items():
                    assert a0*b0>0
                    if abs(a0)>=abs(b0):
                        out[abs(a0)-1][abs(b0)-1]+=(1 if b0>0 else -1)*y*z
        # Build and free any native library in the subprocess.
        subprocess.run([sys.executable,'-B',str(here.parent/'density_band'/'product.py'),tmp],
                       check=True,stdout=subprocess.PIPE)
        gram=np.fromfile(work/'mat',dtype='<i8').reshape(N,N)
        result=json.loads((work/'result.json').read_bytes())
        fee=result['charge']
        assert result['orbits']==len(raw)
        assert (fee-N)*G>=t and ((fee-N)*G-t)**2>=4*t*norm
        for i,col in enumerate(out):
            for j,w in enumerate(col):
                assert abs(w-(int(gram[i,j])+(fee if i==j else 0))*G)<G
        return dict(cutoff=R,states=N,rows=len(raw),entries=t,norm2=norm,charge=fee)
if __name__=='__main__':
    small=price()
    print(json.dumps(small,indent=1),flush=True)
    if '--small' not in sys.argv:
        print(json.dumps(census(133),indent=1))
