"""From unwhitened drift monomials, check all 60+ generator columns through degree 3."""
from low import *
from control import columns
from collections import Counter
from itertools import combinations
maps=[bytes.maketrans(bytes(range(123)),bytes(
        M.idx[tuple(p[j]*k[i[j]] for j in range(3))]for k in M.K))
          for i in permutations(range(3))for p in product((-1,1),repeat=3)]
@cache
def canon(h):return min(bytes(sorted(h.translate(m)))for m in maps)
def q(i):return F(1487,500)+9*sum(x*x for x in M.K[i])
m=F(103,125)
trace=sum(1/q(i)for i in range(123))
eps=F(987,500)-(m*m+trace)/2
bias=F(1,50)*sum((q(i)-q(61))/q(i)for i in range(123))-m*(1+trace/2)-m**3/6
@cache
def momentum_pairs(k):
    return [(i,M.idx[w]) for i,y in enumerate(M.K)
            if (w:=tuple(a-b for a,b in zip(k,y)))in M.idx]
@cache
def drift(i):
    k=M.K[i]
    z=Counter({bytes([i]):eps})
    if i==61:z[b'']=bias
    for a,b in momentum_pairs(k):
        z[bytes(sorted([a,b]))]+=-m/2-F(9,50)*sum(x*y for x,y in zip(M.K[a],M.K[b]))
    for a,y in enumerate(M.K):
        for b,c in momentum_pairs(tuple(u-v for u,v in zip(k,y))):
            z[bytes(sorted([a,b,c]))]-=F(1,6)
    return z
def col(h):
    out=Counter({h:-sum(q(i)for i in h)})
    for a,i in enumerate(h):
        R=h[:a]+h[a+1:]
        for W,b in drift(i).items():
            for mask in range(1<<len(R)):
                c=b
                T=W
                for j,u in enumerate(R):
                    if (mask>>j)&1:
                        v=122-u
                        t=T.count(v)
                        if not t:
                            c=F()
                            break
                        c*=t/q(u)
                        T=T.replace(bytes([v]),b'',1)
                if not c:continue
                T+=bytes(u for j,u in enumerate(R)if not (mask>>j)&1)
                out[canon(bytes(sorted(T)))]+=c
    return out
if __name__=='__main__':
    C=columns(3)
    for h,v in C.items():
        w=col(h)
        assert v==w,h
    print(len(C),'columns verified, nonzeros',sum(len(x)for x in C.values()))
