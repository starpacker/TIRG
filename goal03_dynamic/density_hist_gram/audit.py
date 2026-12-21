"""Unpooled direct rational overlap for a sparse, non-spherically symmetric test."""
from grams import *
from collections import defaultdict,Counter
from itertools import combinations_with_replacement,combinations
from math import prod
def star(d):
    ids=[i for i,z in enumerate(M.K)if sum(x*x for x in z)<=1]
    words=[h for h in combinations_with_replacement(ids,d)if not any(map(sum,zip(*(M.K[i]for i in h))))]
    # Deliberately uneven under permutations of the axes, even under the camera stabilizer.
    values=[3+sum((1+i)*(k-61)for i,k in enumerate(h))for h in words]
    return np.array(words,np.uint8),np.array(values,np.uint32)
def mat(d,r,data):
    rows=defaultdict(Counter)
    for w,x in zip(*data):
        w=bytes(w)
        for p in combinations(range(d),r):
            t=bytes(h for i,h in enumerate(w)if i not in p)
            a=bytes(w[i]for i in p)
            rows[t][a]+=int(x)
    result=Counter()
    for k,g in rows.items():
        for a,b in product(g,repeat=2):
            result[a,b]+=M.fact(k)*g[a]*g[b]
    return result
def transform_pair(z,p):
    return bytes(sorted(maps[p][i]for i in z))
def dot(G,H,p):
    return sum(v*M.fact(a)*M.fact(b)*H[transform_pair(a,p),transform_pair(b,p)]for (a,b),v in G.items())
def run():
    gram={}
    with native()as api:
        for d in range(2,7):
            h,v=star(d)
            assert 1<=min(v)<=max(v)<1<<24
            assert not api.update(d,len(h),h.ctypes.data,v.ctypes.data)
            for r in (2,3):
                if d>=r:gram[d,r]=mat(d,r,(h,v))
        table=emit(api)
    for a in range(2,7):
        g=Counter()
        for (x,y),v in gram[a,2].items():
            p=sum(1024*i+32*j+k for i,j,k in (M.K[q]for q in x))
            g[p]+=v*v*M.fact(x)*M.fact(y)
        assert dict(g)==table['self2'][a]
        for b in range(2,7):
            s=0
            for p in range(48):
                assert dot(gram[a,2],gram[b,2],p)==table['cross'][p][a][b]
                if min(a,b)>=3:
                    s+=dot(gram[a,3],gram[b,3],p)
            assert 2*s==table['pooled'][a][b]
    print('Two-edge oriented and three-edge averaged Grams',48*25,16)
if __name__=='__main__':run()
