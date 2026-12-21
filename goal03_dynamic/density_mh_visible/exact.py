"""Exact conditional Wick products for the raw visible clock of the original cameras."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac,lcm,comb
from itertools import product
from collections import Counter
from functools import lru_cache
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'goal03r4_next/tangent_source'))
from price import rt
from q4 import moment
def zmuls(kind):
    vis=[(1,0,0),(1,1,0),((1,2,0)if kind=='A'else(-2,-1,0))]
    legs=[tuple(s*t for t in u)for u in vis for s in (1,-1)]
    Q={k:45*sum(t*t for t in k)+8 for k in product(range(-3,4),repeat=3)if sum(t*t for t in k)<=9}
    den=10*lcm(*Q.values())
    M={}
    for k in Q:
        M[k]=[]
        for i,p in enumerate(legs):
            q=tuple(x+y for x,y in zip(p,k))
            if q not in Q:continue
            z=9*sum(x*y for x,y in zip(k,q))*(den//(10*Q[k]))
            if z:M[k].append((i,q,z))
    zero=6*(0,)
    @lru_cache(maxsize=None)
    def step(t,i):
        return t[:i]+(t[i]+1,)+t[i+1:]
    @lru_cache(maxsize=None)
    def ok(t):return sum(max(t[i],t[i+1])for i in (0,2,4))<=4
    # For given start, the accumulated signed counts determine the current mode.
    traces=Counter()
    for root in Q:
        state={(root,zero):1}
        for _ in range(8):
            nxt=Counter()
            for (k,t),w in state.items():
                for i,u,z in M[k]:
                    n=step(t,i)
                    if ok(n):nxt[u,n]+=w*z
            for (k,t),y in nxt.items():
                if k==root:traces[t]+=y
            state=nxt
    # coefficient of total degree n in log mgf, multiplied by n*den^n
    c={t:2**(sum(t)-1)*b for t,b in traces.items()if b}
    @lru_cache(maxsize=None)
    def moment_scaled(t):
        if t==zero:return F(1)
        s=F()
        for u,v in c.items():
            if all(a>=b for a,b in zip(t,u)):s+=v*moment_scaled(tuple(a-b for a,b in zip(t,u)))
        return s/sum(t)
    out=Counter()
    for p in product(range(5),repeat=3):
        n=sum(p)
        if not 0<n<=4:continue
        t=tuple(i for r in p for i in (r,r))
        z=moment_scaled(t)/den**(2*n)
        for i in p:z*=fac(i)
        if max(p)==n:
            assert z*fac(n)==moment(vis[p.index(n)])[n-1]
        out[n]+=z*fac(n)/1000**n
    return dict(out)
if __name__=='__main__':
    for kind in ('A','B'):
        v=zmuls(kind)
        print(kind,[float(v[n])for n in range(1,5)])
