"""Degree 8 and 7 slots of the finite-minus-origin form with exactly two D insertions.

Unaveraged, includes the full multiset of scalar and differential indices. Uses all
three finite arms, not the stationary resolvent. No sample, archive or trajectory.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as multisets,product
from math import factorial
from pathlib import Path
import json,sys
assert __debug__

here=Path(__file__).resolve().parent
ball=tuple(v for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9)
ids={x:i for i,x in enumerate(ball)}
zero=ids[(0,0,0)]
assert len(ball)==123 and zero==61
Q=tuple(2974+9000*sum(j*j for j in x) for x in ball)
a,d,c=[ids[t] for t in [(1,0,0),(-1,-1,0),(1,2,0)]]
W=((6,-4,1),(-4,1,0),(1,0,0))
V=750
T=10**43
N=54
assert N%2==0


def pairings():
    for E,G,J,k in (((a,),(c,d),(d,),3),((a,d),(c,),(d,),1),((a,),(c,),(d,d),1)):
        yield tuple(sorted(E)),G,tuple(sorted(J)),k
        yield tuple(sorted(J)),G,tuple(sorted(E)),-k


@lru_cache(None)
def vertices(n):
    """Scaled by V, sorted replacement tuples, all ordered multiplicities included."""
    out=[[[] for _ in range(n+1)] for _ in ball]
    for w in multisets(range(123),n):
        k=tuple(sum(ball[i][h] for i in w) for h in range(3))
        i=ids.get(k)
        if i is None:
            continue
        if n==3:
            j=6 if w[0]==w[2] else (2 if w[0]==w[1] or w[1]==w[2] else 1)
            b=-(V//j)
        else:
            u,v=w
            b=(-309-135*sum(x*y for x,y in zip(ball[u],ball[v])))*(1 if u==v else 2)
        for need in range(w.count(zero)+1):
            out[i][need].append((w,b))
    return out


def advance(S,orders,need):
    """All chronological substitutions backward from a scalar polynomial."""
    r=sum(Q[j] for j in S)
    if not orders:
        if S.count(zero)>=need:
            yield S,1,(r,)
        return
    n=orders[0]
    nxt=orders[1:]
    # A replacement with l legs gains at most l-1 zero slots, including when
    # its input is itself the uniform mode.
    floor=need-sum(l-1 for l in nxt)
    mapping=vertices(n)
    for h,i in enumerate(S):
        rest=S[:h]+S[h+1:]
        req=max(0,floor-rest.count(zero))
        if req>n:
            continue
        for P,b in mapping[i][req]:
            U=tuple(sorted(rest+P))
            if not nxt:
                yield U,b,(r,sum(Q[j] for j in U))
            else:
                for X,z,t in advance(U,nxt,need):
                    yield X,b*z,(r,)+t


@lru_cache(None)
def poly(rates):
    """Numerators over a common positive denominator for the simplex series."""
    n=len(rates)
    assert n>=2
    H=[1]+[0]*N
    for u in rates:
        for i in range(1,N+1):
            H[i]+=u*H[i-1]
    g=1
    for i in range(N,-1,-1):
        H[i]*=g
        g*=250000*(n+i-1)
    return H,250**(n-2)*250000**N*factorial(n+N-1)


@lru_cache(None)
def integral(rates,j):
    H,D=poly(rates)
    v=H[-1]
    for i in range(N-1,-1,-1):
        v=H[i]-j*v
    factor=T*j**(len(rates)-2)
    lo=((v-j**N*H[N])*factor)//D
    hi=-((-v*factor)//D)
    assert 0<lo<=hi
    return lo,hi


@lru_cache(None)
def temporal(left,right):
    """Enclosure in units 1/(1000*T*T), including the W sum."""
    lo=hi=0
    scale=1000
    if len(right)==1:
        scale=-right[0]
        right=(0,)+right
    for u,v in product(range(3),repeat=2):
        k=W[u][v]*scale
        if not k:
            continue
        a0,a1=integral(left,u+1)
        b0,b1=integral(right,v+1)
        if k>0:
            lo+=k*a0*b0
            hi+=k*a1*b1
        else:
            lo+=k*a1*b1
            hi+=k*a0*b0
    assert hi>=lo
    return lo,hi


def expansions(order,minzero):
    assert order in (7,8)
    shapes=((3,3),) if order==8 else ((2,3),(3,2))
    for E,G,J,w in pairings():
        for sizes in shapes:
            # Three independent arms: late J, outer scalar M, differentiated E.
            for j in range(3):
                for b in range(3-j):
                    late,mid,early=sizes[:j],sizes[j:j+b],sizes[j+b:]
                    nE=sum(t-1 for t in early)
                    nM=sum(t-1 for t in mid)
                    ee={}
                    for Y,y,ry in advance(J,late,minzero-nM-nE):
                        M=tuple(sorted(G+Y))
                        for X,x,rx in advance(M,mid,minzero-nE):
                            need=max(0,minzero-X.count(zero))
                            if need not in ee:
                                ee[need]=tuple(advance(E,early,need))
                            for Z,z,rz in ee[need]:
                                word=tuple(sorted(X+Z))
                                assert len(word)==order and word.count(zero)>=minzero
                                left=tuple(sorted(rx+rz))
                                right=tuple(sorted(ry))
                                yield (j,b,2-j-b),word,Z,w*x*y*z,left,right


def raw_terms(order=8,minzero=2,S=10**32,stats=None):
    out=defaultdict(lambda:defaultdict(lambda:[0,0]))
    divisor=3*V**2*1000*T**2
    for channel,word,Z,mul,left,right in expansions(order,minzero):
        x,y=temporal(left,right)
        if mul<0:
            x,y=y,x
        b=mul*S
        lo=(b*x)//divisor
        hi=-((-b*y)//divisor)
        raw=out[word]
        for i in Z:
            lim=raw[i]
            lim[0]+=lo
            lim[1]+=hi
        if stats is not None:
            stats[''.join(map(str,channel))]+=1
    return out


def coefficients(order=8,minzero=2):
    S=10**32
    return {(w,i):(F(lo,S),F(hi,S)) for w,v in raw_terms(order,minzero,S).items() for i,(lo,hi) in v.items()}


def check(n,minimum):
    stats=Counter()
    data=raw_terms(n,minimum,stats=stats)
    widths=[]
    groups=Counter()
    for w,by in sorted(data.items()):
        assert all(sum(ball[i][k] for i in w)==0 for k in range(3))
        assert all(i in w for i in by)
        groups[w.count(zero)]+=1
        for i,(x,y) in by.items():
            assert x<=y
            widths.append(y-x)
    assert set(stats)=={'002','011','020','101','110','200'}
    return dict(order=n,min_uniform=minimum,sign='finite minus origin',slots=len(widths),
                distinct_words=len(data),words_by_uniform=dict(sorted(groups.items())),
                expansions_by_late_outer_early=dict(sorted(stats.items())),
                max_width_units_1e32=max(widths))


if __name__=='__main__':
    n=int(sys.argv[1]) if sys.argv[1:] else 8
    print(json.dumps(check(n,n-6),indent=2))
