"""Forward enumeration by zero count, independent of the target list and inverse matching."""
from pathlib import Path
import sys
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'static_bridge'))
import screen as s
import cert as c
from stein import *
assert __debug__
@cache
def step(S,final):
    # No contraction creates a zero leaf. A new rooted vertex gains at most two.
    need=3 if final else 1
    cts=Counter()
    for i,x in enumerate(S):
        for E,C0 in splits(S[:i]+S[i+1:],3):
            z=max(0,need-E.count(zero))
            if len(C0)+z>3:continue
            p=total((x,)+C0)
            for n in range(4-len(C0)-z):
                for w in fresh(p,n):
                    u=tuple(sorted((zero,)*z+w))
                    cts[tuple(sorted(E+u))]+=vertex(x,C0,u)
    return cts

def run():
    s.decimal=c.I
    s.rate=c.exactrate
    s.decay=c.exact
    acc=Counter()
    def pay(A,value):
        for T,x in A.items():
            if T.count(zero)>=3:
                acc[canon(T)]+=value*x
    G=groups()[0]
    H=tuple(sorted(legs))
    # No dynamic insertion.
    p=sum(s.fil(r,t)*w for (r,t),w in base(G).items())*F(1,rate(H))
    for X,v in step(H,False).items():pay(step(X,True),p*(v/rate(X)))
    for pattern,w in G.items():
        E,M,T=s.words(pattern)
        U=tuple(sorted(M+T))
        q1,q2=rate(U),rate(T)
        def cross(A,B):
            for Z,y in insert(A,E).items():
                if not Z:continue
                pay(step(Z,True),B*(y/rate(Z)))
        for X,f in step(U,False).items():
            r=rate(X)
            cross(X,s.fil((q1,r),(q2,))*(w*f))
            for Z,v in step(X,True).items():
                pay(insert(Z,E),s.fil((q1,r,rate(Z)),(q2,))*(w*f*v))
        for X,f in step(T,False).items():
            r=rate(X)
            for Z,v in step(X,True).items():
                for Y,t in insert(Z,M).items():
                    pay(insert(Y,E),s.fil((rate(Y),),(q2,r,rate(Z)))*(w*f*v*t))
            for Y,t in insert(X,M).items():
                l=rate(Y)
                cross(Y,s.fil((l,),(q2,r))*(w*f*t))
                for Z,v in step(Y,True).items():
                    pay(insert(Z,E),s.fil((l,rate(Z)),(q2,r))*(w*f*t*v))
    ref=json.loads((here0/'extra.json').read_bytes())
    assert len(acc)==len(ref['rows'])
    counts=Counter()
    for name,T,a,b in ref['rows']:
        k=tuple(tuple(x) for x in T)
        val=acc[k]
        assert F(a)<=F(val.a,c.SCALE)<=F(val.b,c.SCALE)<=F(b)
        counts[len(k),k.count(zero)]+=1
    return dict(orbits=len(acc),by_degree_and_zeros={str(k):n for k,n in sorted(counts.items())})
if __name__=='__main__':print(json.dumps(run(),indent=1))
