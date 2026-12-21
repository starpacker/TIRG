"""Connected cubic, undirected, loopless Wick graphs. Parallel edges are allowed."""
from collections import Counter
from itertools import combinations_with_replacement,permutations,combinations,product
from math import factorial,prod,comb,lcm as least_common
from fractions import Fraction as F
import json


def connected(edges,n):
    seen={0}
    for _ in range(n):
        for a,b in edges:
            if a in seen or b in seen:seen.update((a,b))
    return len(seen)==n


def generate(n):
    # Number vertices in order of discovery, with 0 the root.
    def emit(i,known,rem,edges):
        if i==n:
            yield edges
            return
        if i>=known:return
        for row in combinations_with_replacement(range(i+1,n),rem[i]):
            mult=Counter(row)
            hi=max(known,max(row,default=i)+1)
            if any(j not in mult for j in range(known,hi)):continue
            if any(d>rem[j] for j,d in mult.items()):continue
            val=rem.copy()
            for j in row:val[j]-=1
            yield from emit(i+1,hi,val,edges+tuple((i,j) for j in row))
    return emit(0,1,[3]*n,())


def canonical(edges,n):
    # All discovery orders; the multiplicity of the minimal labelling is |Aut_V|.
    nbrs=[set() for _ in range(n)]
    for i,j in edges:
        nbrs[i].add(j)
        nbrs[j].add(i)
    def order(v,L):
        if len(L)==n:
            mp={a:i for i,a in enumerate(L)}
            yield tuple(sorted((min(mp[i],mp[j]),max(mp[i],mp[j])) for i,j in edges))
        else:
            for p in permutations(nbrs[L[v]].difference(L)):
                yield from order(v+1,L+p)
    ct=Counter(k for i in range(n) for k in order(0,(i,)))
    assert len(set(ct.values()))==1
    return min(ct),ct[min(ct)]


def matchings(edges,n):
    return [m for m in combinations(range(len(edges)),n//2)
            if len({u for i in m for u in edges[i]})==n]


def graphs(n,allow_bridges=False):
    found={}
    for E in generate(n):
        if E in found:continue
        if not allow_bridges and any(not connected(E[:i]+E[i+1:],n) for i in range(len(E))):continue
        K,aut=canonical(E,n)
        if K in found:continue
        den=aut*prod(factorial(v) for v in Counter(K).values())
        found[K]=(F(factorial(n),den),aut)
    return sorted(found.items())


def shell(k):
    return sum(x*x for x in k)


points=[k for k in product(range(-3,4),repeat=3) if 0<shell(k)<=9]
assert len(points)==122
index={v:i for i,v in enumerate(points)}
W=[4500*shell(k)+1487 for k in points]
lcm=least_common(*W)
G=[lcm//w for w in W]
add=[[index.get(tuple(a+b for a,b in zip(i,j)),-1) for j in points] for i in points]
opp=[index[tuple(-x for x in v)] for v in points]
pairs=[[] for v in points]
for i,row in enumerate(add):
    for j,k in enumerate(row):
        if k!=-1:pairs[k].append((i,j))


def triples():
    actions=[[index[tuple(sig[z]*v[perm[z]] for z in range(3))] for v in points]
             for perm in permutations(range(3)) for sig in product((-1,1),repeat=3)]
    seen=set()
    for k,ls in enumerate(pairs):
        for i,j in ls:
            triple=i,j,opp[k]
            if triple in seen:continue
            orbit={(a[i],a[j],a[opp[k]]) for a in actions}
            seen.update(orbit)
            yield (i,j,opp[k],len(orbit))
    assert len(seen)==sum(map(len,pairs))


first=list(triples())
if __name__=='__main__':
    for n in [2,4,6,8]:
        z=graphs(n)
        print(n,len(z),[(E,A) for E,A in z] if n<8 else '')
    print(len(first))
