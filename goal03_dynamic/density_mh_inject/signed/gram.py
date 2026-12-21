"""Axis-sensitive version of the quadratic Gram, resolving all signed pair sums."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from joint import *
import marginal
from types import FunctionType
V={p:[(1,0,0),(1,1,0),w]for p,w in zip('AB',[(1,2,0),(2,1,0)])}
def sign(k):return max(k,tuple(-x for x in k))
def space(k):return K.index(1+9*dot(k,k)) if dot(k,k)<=9 else -1
@cache
def hidden(camera):
    signed={sign(k):9+i for i,k in enumerate(V[camera])}
    pairs={(i,j):add(i,j)for i in S for j in S}
    rank={k:signed.get(sign(k),space(k))for k in set(pairs.values())}
    t={i:Counter()for i in S}
    groups={sign(h):Counter()for h in set(pairs.values())}
    N=Counter(map(sign,set(pairs.values())))
    M=Counter(map(sign,S))
    slots={g:Counter()for g in M}
    for (i,j),h in pairs.items():
        if rank[h]>=0:t[i][rank[h]]+=p[i]*p[j]*81*dot(i,j)**2
    for i,j,k in combinations_with_replacement(S,3):
        l=tuple(-a-b for a,b in zip(pairs[i,j],k))
        if l<k or l not in p:continue
        word=(i,j,k,l)
        mult=24//prod(fac(m)for m in Counter(word).values())*prod(p[x]for x in word)
        terms=Counter()
        for a,b,d in ((j,k,l),(k,l,j),(l,j,k)):
            h=pairs[i,a]
            if rank[h]>=0:terms[rank[h]]+=81*dot(i,a)*dot(b,d)
        incidence=[slots[sign(h)]for h in word]+[groups[sign(pairs[i,a])]for a in (j,k,l)]
        for x,b in terms.items():
            for y,r in terms.items():
                z=b*r*mult
                for row in incidence:row[x,y]+=z
    return t,slots,M,groups,N
@cache
def specific(camera):
    if camera=='*':return marginal.form
    # Reuse the contraction law with an isolated cache; never rebind marginal.gram.
    f=FunctionType(marginal.form.__wrapped__.__code__,dict(vars(marginal),gram=lambda:hidden(camera)))
    vals=tuple([F(-1),*axis])
    assert f((*vals,*(vals[space(k)] for k in V[camera])))==marginal.form(vals)
    return cache(f)
def lengths(camera,w):
    solve=specific(camera)
    assert len(w)==9
    z=tuple(w) if camera=='*' else (*w,F(0),F(0),F(0))
    full=(F(1),)*len(z)
    a=solve(z)[0]/solve(full)[0]
    mu,v,x,y=solve(tuple(t-a for t in z))
    assert mu==0
    return a,rt(cs*v),rt(cs,4)*(rt(x,4)+rt(y,4))
if __name__=='__main__':
    assert __debug__
    for name in '*AB':
        print(name,*map(float,lengths(name,(F(0),*(1+24*a for a in axis)))),flush=True)
