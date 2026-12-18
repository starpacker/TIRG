"""Independent tuples + missing-edge and 4-cycle evaluation. No packed momenta."""
from math import lcm,prod
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product as cart,combinations
import wick4
def add(x,y):
    return x[0]+y[0],x[1]+y[1],x[2]+y[2]
def sub(x,y):
    return x[0]-y[0],x[1]-y[1],x[2]-y[2]
def independent(c):
    allowed=tuple(cart(range(-3,4),repeat=3))
    K={k:9*sum(x*x for x in k) for k in allowed if sum(x*x for x in k)<=9}
    assert len(K)==123
    q={k:1/(c+v) for k,v in K.items()}
    m=sum(q.values())
    b=(c-1)/2-m/4
    scale=lcm(*(v.denominator for v in q.values()))
    A=[{(0,0,0):1}]
    Q={k:int(v*scale) for k,v in q.items()}
    for i in range(4):
        buf=defaultdict(int)
        for p,x in A[i].items():
            for r,y in Q.items():buf[add(p,r)]+=x*y
        A.append(dict(buf))
    @lru_cache(None)
    def cycle():
        # Opposite edge vectors p, p', common total s.
        pairs=defaultdict(list)
        for p,x in Q.items():
            for t,y in Q.items():pairs[add(p,t)].append((p,x*y))
        out=0
        for s,row in pairs.items():
            out+=sum(x*y*A[2][sub(p,v)]*A[2][sub(add(p,v),s)] for p,x in row for v,y in row)
        return out
    @lru_cache(None)
    def missing(a,b,c,d,e):
        ab={p:A[a][p]*A[b][p] for p in A[min(a,b)]}
        cd={r:A[c][r]*A[d][r] for r in A[min(c,d)]}
        return sum(x*y*A[e].get(add(p,r),0) for p,x in ab.items() for r,y in cd.items())
    edges=tuple(combinations(range(4),2))
    def exact(w):
        a=w.index(0) if 0 in w else -1
        if a<0:
            assert sorted(w)==[1]*4+[2]*2
            return cycle()
        i,j=edges[a]
        k,l=sorted(set(range(4))-{i,j})
        def d(i,j):return w[edges.index(tuple(sorted((i,j))))]
        return missing(d(i,k),d(i,l),d(j,k),d(j,l),d(k,l))
    # Wick recursion, no factorial formula.
    @lru_cache(None)
    def pair(d):
        if not any(d):return Counter({(0,)*6:1})
        i=next(i for i,v in enumerate(d) if v)
        result=Counter()
        for j in range(i+1,4):
            if not d[j]:continue
            e=list(d);e[i]-=1;e[j]-=1
            for w,n in pair(tuple(e)).items():
                t=list(w);t[edges.index((i,j))]+=1
                result[tuple(t)]+=n*d[j]
        return result
    vals=[]
    for n in range(5):
        v=F(0)
        for d in cart((2,4),repeat=n):
            coeff=b**d.count(2)*F(-1,24)**d.count(4)
            sums=sum(mult*exact(w) for w,mult in pair(d+(0,)*(4-n)).items())
            v+=coeff*F(sums,scale**(sum(d)//2))
        vals.append(v)
    return m,vals
if __name__=='__main__':
    assert __debug__
    c=F(14,5)
    v=independent(c)
    assert v==wick4.moments(c)
    print('exact tuple, missing-edge, cycle and Wick recursion reproduced')
    print('covariance trace',v[0])
    for i,x in enumerate(v[1]):print('E Y^'+str(i),x)
