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
    flip={v:1<<min(i,122-i) if waves[v]==45 else 0 for i,v in enumerate(waves)}
    assert len(set(flip.values()))==13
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
    assert len(pairs)==829 and sum(rows.values())==336768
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
        variance=prod(F(1,500)*F('1.1' if j==1 else '1.0001')**2 if n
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
    assert total==sum(second.values()) and entry.cache_info().currsize==70
    a=max(x/orbit_count(k) for k,x in first.items())
    b=max(x/orbit_count(p) for p,x in second.items())
    assert total<F('.004892')**2
    assert a<F('.277')**2*total and b<F('.128')**2*total
    print('ordered terms, distinct coefficients, digest',sum(rows.values()),
          entry.cache_info().currsize,sha256(str(sorted(rows.items())).encode()).hexdigest())
    print('variance, maximal block squared fractions',float(total),float(a/total),float(b/total))
    return total,a,b

@lru_cache(None)
def matches(state,d):
    # State lists unmatched counts at other vertices. Match all d legs
    # of the chosen one and merge states equivalent by permutation.
    rows=Counter()
    def rec(i,remain,prefix,count):
        if remain==0:
            rows[tuple(sorted(prefix+state[i:]))]+=count
        elif i<len(state):
            r=state[i]
            for k in range(min(r,remain)+1):
                rec(i+1,remain-k,prefix+((r-k,) if k<r else ()),count*comb(r,k))
    rec(0,d,(),factorial(d))
    assert sum(rows.values())==comb(sum(state),d)*factorial(d)
    return tuple(rows.items())

def diagrams(order,ratios=(1000,277,128,277,1000)):
    # Each remaining vertex contributes its local matrix norm times 1000.
    # A vertex with zero unmatched legs also contributes 1000.
    @lru_cache(None)
    def value(state):
        if not state:return 1
        def choose(d):
            i=state.index(d)
            return ratios[d]*sum(count*value(rest)*1000**(len(state)-1-len(rest))
                        for rest,count in matches(state[:i]+state[i+1:],d))
        return min(choose(d) for d in set(state))
    return F(value((4,)*order),1000**order*24**(order//2))

@lru_cache(None)
def price():
    var,_,_=norms()
    # Independent Wick count when all matrix norms are replaced by 1.
    # This is E He_4(Z)^m/(4!)^(m/2) by the same no-self-pair rule.
    for m in (2,4,6,8):
        poly=[1]
        for _ in range(m):
            old=poly
            poly=[0]*(len(old)+4)
            for i,x in enumerate(old):
                poly[i]+=3*x;poly[i+2]-=6*x;poly[i+4]+=x
        target=sum(v*prod(range(1,i,2)) for i,v in enumerate(poly))
        assert diagrams(m,(1000,)*5)==F(target,24**(m//2))
    a=diagrams(12)
    b=a*var**6
    print('12th diagram factor, moment, norm',float(a),float(b),float(b)**(1/12))
    assert b<F('.06754')**12
    return b
if __name__=='__main__':price()
