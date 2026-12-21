"""Exact overlap of two different Gaussian raising operators before summing high words."""
from pathlib import Path
import sys,json
from itertools import combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import prod,factorial
from functools import cache
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'cubic_control'))
import quick as q
def cov(H):return F(500**len(H),prod(q.q[i]for i in H))
K=[(s-1487)//500 for s in q.q]
def mom(H):return sum(q.w[i]for i in H)
def nu(H):return sum(K[i]for i in H)
def force(r,x,l):
    # l is total spatial K of the fresh legs; x is their sum.
    return -F(1,6)if r==3 else F(l-K[x],100)-F(103,250)
def direct(a,r):
    out=Counter()
    for h,z in a.items():
        for t,x in enumerate(h):
            A=h[:t]+h[t+1:]
            for p,d in q.replacement(q.w[x],r):
                out[q.canon(A+p)]+=z*d*force(r,x,nu(p))
    return out
def contraction(a,k):
    # Delete k+1 distinct positions, then sum each type once per group transform.
    R=defaultdict(Counter)
    for h,z in a.items():
        assert q.canon(h)==h and mom(h)==0
        for T in set(bytes(t)for t in combinations(h,k+1)):
            b=bytearray(h)
            for i in T:b.remove(i)
            b=bytes(b)
            f=q.canon(b)
            for i in set(T):
                Q=T.replace(bytes([i]),b'',1)
                mult=q.mul(h)//q.mul(Q)
                c=z*cov(Q)*mult
                for g in q.trans:
                    if bytes(sorted(b.translate(g)))==f:R[f][g[i],nu(Q)]+=c
    return R
@cache
def shared(momentum,k):
    out=Counter()
    for h,m in q.replacement(momentum,k):out[nu(h)]+=m*cov(h)
    return out
def folded(A,B,r,s,m,k):
    t=F()
    for f in A.keys()&B.keys():
        u=F()
        co=mom(f);h=nu(f)
        for (x,l),z in A[f].items():
            for (y,j),w in B[f].items():
                for v,c in shared(q.w[x]+q.w[y]+co,k).items():
                    den=1487*m+500*(h+l+j+v)
                    u+=z*w*c*force(r,x,j+v)*force(s,y,l+v)*500/den
        t+=u*q.orbit(f)*cov(f)/q.mul(f)
    return t*factorial(r)*factorial(s)/(48**2*factorial(k))
def gram(x,y):
    return sum(x[h]*y[h]*q.mul(h)*cov(h)*500/(q.orbit(h)*q.rate(h))for h in x.keys()&y.keys())
def small():
    p=q.id0[(1,0,0)];a=q.id0[(0,1,0)]
    d=q.id0[(-1,-1,0)]
    b=[p,a,d,122-p,122-a,122-d]
    def source(n):
        z=61
        H=[[z]*n,[p,122-p]+[z]*(n-2),[p,a,d]+[z]*(n-3),b+[z]*(n-6)]
        return {q.canon(bytes(h)):F(i*3-5,1+i)for i,h in enumerate(H)}
    stats={}
    for m,r,s in [(10,3,3),(9,3,2),(9,2,2),(9,3,3)]:
        x=source(m-r+1);y=source(m-s+1)
        X=direct(x,r)
        Y=direct(y,s)if r!=s else X
        diag=gram(X,Y)
        z=[folded(contraction(x,s-k),contraction(y,r-k),r,s,m,k)for k in range(min(r,s)+1)]
        assert sum(z)==diag and diag
        stats[f'{m}_{r}_{s}']=dict(outputs=[len(X),len(Y)],total=str(diag),by_shared=[str(p)for p in z])
    return stats
if __name__=='__main__':print(json.dumps(small(),indent=1))
