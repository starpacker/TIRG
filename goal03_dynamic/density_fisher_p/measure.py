"""Low-rank norms of the certified trial density and comparison by the centered radius."""
from itertools import permutations,product
from math import prod,factorial as fac
from collections import Counter
from functools import cache
from qblocks import F,read,up,fmt
@cache
def center():
    a=[x for x in product(range(-3,4),repeat=3)if sum(i*i for i in x)<=9]
    q=[F(1487,500)+9*sum(i*i for i in x)for x in a]
    assert len(a)==123 and a[61]==(0,0,0)
    x=[F()]*5
    for w,test,u in read('adjoint4/g'):
        word=bytes.fromhex(w)
        orbit={tuple(sorted(tuple(s[j]*a[i][z[j]]for j in range(3))for i in word))
               for s in product((-1,1),repeat=3)for z in permutations(range(3))}
        val=F(round(u*10**12),10**12)**2*len(orbit)/prod(fac(i)for i in Counter(word).values())/prod(q[i]for i in word)
        assert abs(val-test*test)<1e-10
        x[len(word)]+=val
    assert x[0]==1
    return [up(t)for t in x]
def lift(v,g4,g8):
    error=F(read('hist_radius/357')['error'])
    central=g4+sum(i*j for i,j in zip(center()[1:],v[1:]))
    return central+error*up(min(g8,sum(t*t for t in v[1:])))
if __name__=='__main__':print(list(map(fmt,center())))
