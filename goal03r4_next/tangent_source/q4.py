"""Upper bound on the fourth moment of a single fixed visible clock q."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import factorial,comb,lcm
from price import rt
def dot(k,t):return sum(a*b for a,b in zip(k,t))
def moment(k):
    V=[s for s in product(range(-3,4),repeat=3) if dot(s,s)<=9]
    q={i:F(8,5)+9*dot(i,i) for i in V}
    # Quadratic Re(f_k). Normalized covariance contracts opposite indices.
    # (C A)_ab = .09 (a.b) 1_{b-a=+-k}/q_a .
    d=lcm(*(q[a].numerator for a in V))*100
    entries={a:{} for a in V}
    for a in V:
        for sign in [-1,1]:
            b=tuple(i+sign*j for i,j in zip(a,k))
            if b not in q:continue
            v=d*F(9,100)*dot(a,b)/q[a]
            assert v.denominator==1
            entries[a][b]=int(v)
    traces=Counter()
    for a in V:
        u={a:1}
        for j in range(1,9):
            nxt=Counter()
            for b,r in u.items():
                for c,v in entries[b].items():nxt[c]+=r*v
            traces[j]+=nxt[a]
            u=nxt
    assert all(traces[n]==0 for n in (1,3,5,7))
    kappa={n:F(2**(n-1)*factorial(n-1)*traces[n],d**n) for n in range(1,9)}
    m=[F(1)]
    for n in range(1,9):
        m.append(sum(comb(n-1,j-1)*kappa[j]*m[n-j] for j in range(1,n+1)))
    # c_n = E cos^(2n) = binom(2n,n) / 4^n.
    return [m[n]*2**n/comb(n,n//2) for n in (2,4,6,8)]
def price(verbose=True):
    t=F(0)
    for k in [(1,0,0),(1,1,0),(1,2,0)]:
        m=moment(k)
        if verbose:print('mode, E|f|^{2,4,6,8}',k,*map(float,m))
        t+=rt(m[-1],4)
    t*=F('.001')
    a=rt(F('1.717')/F('.62632568'))*t*t
    if verbose:print('sqrt Epi q^4 upper',float(a))
    return a
if __name__=='__main__':
    assert __debug__
    price()
