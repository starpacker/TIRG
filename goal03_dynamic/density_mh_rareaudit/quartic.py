"""Use just the finite allocation of memory_four. Verify every uncompressed pair."""
from collections import Counter,defaultdict
from math import prod,factorial
from fractions import Fraction as F
from itertools import product,permutations,combinations_with_replacement
from functools import lru_cache
from pathlib import Path
def direct():
    path=Path(__file__).resolve().parents[2]/'goal03r4_next'/'memory_four'/'design.txt'
    data=[list(map(int,r.split()))for r in path.read_text('ascii').splitlines()]
    K=sorted(k for k in product(range(-3,4),repeat=3)if sum(t*t for t in k)<=9)
    twice=Counter(tuple(x+y for x,y in zip(p,q))for p in K for q in K)
    triple=Counter()
    for p,z in twice.items():
        for q in K:triple[tuple(x+y for x,y in zip(p,q))]+=z
    Q=[1+9*sum(t*t for t in k)for k in K]
    assert max(twice.values())==123 and max(triple.values())==7009
    assert sum(Q)==6495 and sum(x*x for x in Q)==408471
    kin=set(K);ks=sorted(set(tuple(sorted(map(abs,k)))for k in K))
    neg=lambda k:tuple(-x for x in k)
    V=[k for k in K if k>=neg(k)]
    ids={k:V.index(max(k,neg(k)))for k in K}
    m=Counter(ids.values())
    v=[data[0][ks.index(tuple(sorted(map(abs,k))))]for k in V]
    assert len(V)==62 and min(v)>0
    table=set(tuple(ids[tuple(k[t]*x for t,x in zip(p,s))]for k in V)
              for s in product((-1,1),repeat=3)for p in permutations(range(3)))
    assert len(table)==24
    @lru_cache(maxsize=None)
    def typ(w):return min(tuple(sorted(g[k]for k in w))for g in table)
    words=Counter()
    for p,q,r in combinations_with_replacement(K,3):
        s=tuple(-x-y-z for x,y,z in zip(p,q,r))
        if s<r or s not in kin:continue
        w=(p,q,r,s)
        words[tuple(sorted(map(ids.get,w)))]+=24//prod(factorial(z)for z in Counter(w).values())
    assert sum(words.values())==599011
    groups=sorted(set(map(typ,words)))
    assert len(groups)==len(data)-11==782
    weights=dict(zip(groups,data[11:]))
    pair=Counter()
    for w,n in words.items():
        centers=weights[typ(w)]
        opts=defaultdict(list)
        for j in range(1,4):
            p=(w[0],w[j])
            q=w[1:j]+w[j+1:]
            opts[tuple(sorted((typ(p),typ(q))))].append((p,q))
        assert len(opts)==len(centers) and min(centers)>0
        x=n*prod(v[i]for i in w)
        for opt,k in zip(sorted(opts),centers):
            price=F(x*k,2*sum(centers)*len(opts[opt]))
            for p,q in opts[opt]:
                pair[p]+=price;pair[q]+=price
    assert len(pair)==62*63//2
    bound,where=max((z/(m[i]*m[j]*(2-(i==j))*(v[i]*v[j])**2),(i,j))
        for (i,j),z in pair.items())
    assert bound<F('42.51')
    return dict(pairs=len(pair),classes=len(groups),quartets=len(words),argmax=where,upper=bound)
if __name__=='__main__':
    d=direct();d['upper']=float(d['upper']);print(d)
