"""Second Hodge decomposition of xi=i_(D-U) H. Ordered unwhitened Fourier kernels."""
import sys,runpy,gzip,json
from math import prod,comb,isqrt,factorial as fac
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter,defaultdict
from types import SimpleNamespace
from pathlib import Path
from itertools import combinations,permutations,product
here=Path(__file__).resolve().parent
hd=SimpleNamespace(**runpy.run_path(str(here.parent/'hodge_force'/'check.py')))
assert not hd.raw
def neg(k):return tuple(-v for v in k)
def _total(legs):
    return tuple(sum(k[j]for k in legs) for j in range(3))
def canonical_h(h):
    return tuple(sorted(h))
@lru_cache(maxsize=80000)
def slots(W):
    # external labels are all lower indices; the slot z corresponds to output -z
    Lam=sum(hd.q[i] for i in W)
    A={}
    for i,z in enumerate(W):
        if z not in A:
            # An empty rank-three convolution in the historical kernel gives
            # 0.0. Convert only exact zeros before summing with Fraction.
            A[z]=hd.kernel(neg(z),W[:i]+W[i+1:]) or F()
            assert isinstance(A[z],F)
    p=sum(hd.q[z]*A[z] for z in W)/Lam
    return p,A,Lam
def P(k,legs):
    if k not in hd.K or len(legs)>4 or _total(legs)!=k or any(z not in hd.K for z in legs):
        return F()
    return slots(canonical_h(tuple(legs)+(neg(k),)))[0]
def K(a,k,legs):
    if a not in hd.K or k not in hd.K or len(legs)>3 or any(z not in hd.K for z in legs):
        return F()
    if _total(legs)!=hd.sub(k,a):return F()
    p,A,Lam=slots(canonical_h(tuple(legs)+(a,neg(k))))
    return (len(legs)+1)*(A[neg(k)]-A[a])/Lam
vectors=tuple(hd.K)
index={k:i for i,k in enumerate(vectors)}
assert len(vectors)==123 and vectors==tuple(sorted(vectors))
def action():
    for p in permutations(range(3)):
        for sign in product((-1,1),repeat=3):
            yield bytes.maketrans(bytes(range(123)),bytes(index[tuple(sign[j]*z[p[j]] for j in range(3))]for z in vectors))
group=tuple(action())
def images(h):
    return {bytes(sorted(h.translate(g)))for g in group}
def reps():
    with gzip.open(here.parent/'density_patch'/'operator.gz','rb')as f:
        v=int.from_bytes(f.read(8),'little')
        _,H,_=json.loads(f.read(v))
    assert H[0]=='' and len(H)==11593
    seen=set()
    for u in H[1:]:
        h=bytes.fromhex(u)
        W=tuple(vectors[z]for z in h)
        assert h not in seen and 1<=len(h)<=5 and _total(W)==hd.O
        I=images(h)
        assert h==min(I) and not 48%len(I)
        seen.add(h)
        yield W,len(I)
def ur(x):
    assert x>=0
    y=isqrt(int(x*10**48))
    return F(y+(y*y<x*10**48),10**24)
def fmt(x,n=21):
    t=-((-x*10**n)//1)
    return f'{t//10**n}.{t%10**n:0{n}d}'
def read(x):return json.loads((here.parent/x).with_suffix('.json').read_bytes())
