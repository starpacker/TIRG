# Variation of goal03r3/weakdual/excess/chaos.py with V and unit noise.
"""Pure fourth-order Gaussian chaos from the common linear proposal.
All sums and the Wick diagram bound use exact integers and Fractions.
"""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from math import prod,comb,factorial
from itertools import product
from hashlib import sha256

def table():
    waves={v:9*sum(r*r for r in v) for v in product(range(-3,4),repeat=3)
           if sum(r*r for r in v)<=9}
    assert len(waves)==123 and list(waves)[61]==(0,0,0)
    flip={v:1<<min(i,122-i) if waves[v]==45 else (1<<63 if waves[v] in (27,81) else 0) for i,v in enumerate(waves)}
    assert len(set(flip.values()))==14
    def shell(x):return tuple(sorted(abs(i) for i in x))
    orbit={x:shell(x) for x in waves}
    pairs={}
    for a in waves:
        for b in waves:
            p=tuple(x+y for x,y in zip(a,b))
            pairs.setdefault(p,[]).append((a,b))
    rows=Counter()
    for p,left in pairs.items():
        label=shell(p)
        for a,b in left:
            for c,d in pairs[tuple(-i for i in p)]:
                if flip[a]^flip[b]^flip[c]^flip[d]:
                    tag=tuple(sorted([waves[a],waves[b],waves[c],waves[d]]))
                    rows[tag,orbit[a],label]+=1
    assert len(pairs)==829 and sum(rows.values())>336768
    return rows

@lru_cache(None)
def entry(ks):
    # Sum over all assignments of the four indices to X and noise.
    q=[i+1 for i in ks]
    total=F(0)
    for noise in product((False,True),repeat=4):
        x=[F(1-int(v)) for v in noise]
        d=[1 if n else -F(j,1000) for n,j in zip(noise,q)]
        y=[a+b for a,b in zip(x,d)]
        variance=prod(F(1,500) if n
                       else 1/(j+F('.6')) for n,j in zip(noise,q))
        trap=prod(d)+sum(x[t]*prod(d[i] for i in range(4) if i!=t) for t in range(4))/2
        cross=F(sum(q),2000)*(prod(x)-prod(y))
        total+=variance*(trap+cross)**2/24
    return total

def orbit_count(key):
    # Cubic permutations and independent changes of signs.
    return 6*2**sum(i!=0 for i in key)//prod(factorial(n) for n in Counter(key).values())

@lru_cache(None)
def norms():
    first,second=Counter(),Counter()
    rows=table()
    for (tag,k,p),n in rows.items():
        value=n*entry(tag)
        first[k]+=value
        second[p]+=value
    total=sum(first.values())
    assert total==sum(second.values()) and entry.cache_info().currsize>70
    a=max(x/orbit_count(k) for k,x in first.items())
    b=max(x/orbit_count(p) for p,x in second.items())


    print('ordered terms, distinct coefficients, digest',sum(rows.values()),
          entry.cache_info().currsize,sha256(str(sorted(rows.items())).encode()).hexdigest())
    print('variance, maximal block squared fractions',float(total),float(a/total),float(b/total))
    return total,a,b

def check():
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/weakdual/excess'))
    from chaos import diagrams
    s,a,b=norms()
    assert a<F('.278')**2*s and b<F('.14')**2*s
    for n in [10,12,14]:
        v=diagrams(n,(1000,278,140,278,1000))*s**(n//2)
        print(n,float(v),float(v)**(1/n),flush=True)
if __name__=='__main__':check()
