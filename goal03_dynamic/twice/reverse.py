"""Independent reverse merge of selected full multisets, with rational divided differences."""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations,product
from math import factorial,prod
import sys,json
import exposure as e
sys.path.insert(0,str(e.here.parent/'triangle2'))
import finite as f

assert __debug__
f.N=63
z=e.zero


@lru_cache(None)
def parts(M,n):
    # Each possible monomial pair appears exactly once. These are commutative
    # polynomials, so choose distinct submultisets, not labeled leaves.
    return tuple(sorted({(tuple(M[i] for i in I),tuple(v for i,v in enumerate(M) if i not in I))
                         for I in combinations(range(len(M)),n)}))


def divide(M,G):
    x=list(M)
    for i in G:
        if i not in x:
            return None
        x.remove(i)
    return tuple(x)


@lru_cache(None)
def q(S):
    return f.Q(tuple(e.ball[i] for i in S))


@lru_cache(None)
def merge(S,length):
    rates=(q(S),)
    if length==0:
        return ((S,rates,F(1)),)
    rows=[]
    for p in (2,3):
        for children,R in parts(S,p):
            i=e.ids.get(tuple(sum(e.ball[j][k] for j in children) for k in range(3)))
            if i is None:
                continue
            prev=tuple(sorted(R+(i,)))
            b=-F(1,6) if p==3 else f.vertex(*(e.ball[j] for j in children))
            b*=prev.count(i)*F(factorial(p),prod(factorial(k) for k in Counter(children).values()))
            for U,t,c in merge(prev,length-1):
                rows.append((U,rates+t,b*c))
    return tuple(rows)


def solve(word):
    y=((e.a,),(e.d,),tuple(sorted((e.a,e.d))),(e.d,e.d))
    G={(0,1):(3, (e.c,e.d)),(0,3):(1,(e.c,)),(2,1):(1,(e.c,))}
    G.update({(j,i):(-s,g) for (i,j),(s,g) in list(G.items())})
    out=defaultdict(Counter)
    for nx,ny,nz in product(range(3),repeat=3):
        if nx+ny+nz!=2:
            continue
        for n in range(1,len(word)):
            if not 1+nx<=n<=2+2*nx:
                continue
            for E,M in parts(word,n):
                for U,t,b in merge(E,nx):
                    if U not in y:
                        continue
                    i=y.index(U)
                    for V,r,c in merge(M,ny):
                        for j,endpoint in enumerate(y):
                            if (i,j) not in G:
                                continue
                            s,g=G[i,j]
                            J=divide(V,g)
                            if not J:
                                continue
                            for W,u,d in merge(J,nz):
                                if W!=endpoint:
                                    continue
                                key=tuple(sorted(t+r)),tuple(sorted(u))
                                for h in E:
                                    out[h][key]+=b*c*d*s/3
    ans={}
    for slot,by in out.items():
        v=F(0),F(0)
        for (left,right),b in by.items():
            _,z=f.temporal(left,right)
            v=f.plus(v,f.scale(z,b))
        ans[slot]=v
    return ans


def main():
    result={}
    for n in (8,7):
        data=e.raw_terms(n,n-6)
        keys=sorted(data)
        # Uniform-heavy, interior and extreme momentum witnesses.
        targets=(keys[0],keys[len(keys)//2],max(keys,key=lambda w:w.count(z)))
        for w in targets:
            v=solve(w)
            assert v.keys()==data[w].keys()
            row={}
            for i,(a,b) in v.items():
                lo,hi=data[w][i]
                assert F(lo,10**32)<=a<=b<=F(hi,10**32)
                row[i]=f.interval((a,b))
            result[','.join(str(i) for i in w)]=row
    return result


if __name__=='__main__':
    print(json.dumps(main(),indent=1))
