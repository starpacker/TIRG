"""Highest Wick order support of the exact two-insertion coefficient.
The orbit of the camera induces a finite list of Fourier partitions."""
from pivot import *
import static_price as s

def lattice():
    legs=tuple(s.idof[x] for x in ((1,0,0),(-1,-1,0),(-1,-1,0),(1,2,0)))
    out=defaultdict(list)
    for word in {tuple(g[i] for i in legs) for g in rot}:
        for a,b in combinations(range(4),2):
            u,v=sorted((word[a],word[b]))
            x,y=(word[h] for h in range(4) if h not in (a,b))
            out[u,v].append((x,y))
    return out
pairs=lattice()
@lru_cache(None)
def reach(w):
    # Two untouched, then 1+5 or 3+3 (degree 8), 1+4 or 2+3 (degree 7).
    assert len(w) in (7,8)
    def total(S):
        return s.idof.get(tuple(sum(ball[i][k] for i in S) for k in range(3)))
    for u,v in set(combinations(w,2)):
        options=pairs.get((u,v))
        if not options:continue
        a=list(w)
        a.remove(u)
        a.remove(v)
        target={i for t in options for i in t}
        if any(i in target for i in a):return True # Relax the intermediate sphere.
        if any(total(c) in target for c in combinations(a,3)):return True
    return False
def check():
    # Independent necessary combinatorial tests.
    f=(s.idof[(1,0,0)],s.idof[(1,2,0)],s.idof[(-1,-1,0)],s.idof[(-1,-1,0)])
    assert reach(tuple(sorted(f+(61,)*4)))
    assert not reach((61,)*8)
    assert not reach((0,)*3+(61,61)+(122,)*3)
    return True
