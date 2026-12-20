"""One drift insertion on each of the three exposure arms and the two static insertions.

All arithmetic for coefficients, Wick contractions and time-simplex enclosures is rational.
No trajectory or auxiliary sample is used. The emitted benchmark is not the physical mean.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial
from collections import defaultdict
import json

assert __debug__
a,d,c=(1,0,0),(-1,-1,0),(1,2,0)
legs=(a,d,c,d)
functions=((a,),(d,),(a,d),(d,d))
W=((6,-4,1),(-4,1,0),(1,0,0))
h=F(1,250)
mass=F('2.974')
beta=F('.824')
g=F('.02')
N=25


def pairs():
    # Zero-based antisymmetric g_ij.
    for i,j,w,G in [(0,1,3,(c,d)),(2,1,1,(c,)),(0,3,1,(c,))]:
        yield functions[i],G,functions[j],F(w,3)
        yield functions[j],G,functions[i],F(-w,3)


def add(i,j):
    return tuple(x+y for x,y in zip(i,j))


def neg(i):
    return tuple(-x for x in i)


@lru_cache(None)
def k(i):
    return 9*sum(x*x for x in i)


def q(i):
    return mass+k(i)


def Q(M):
    return sum(q(i) for i in M)


def vertex(p,z):
    return -g*9*sum(x*y for x,y in zip(p,z))-beta/2


def remove(S,j):
    return S[:j]+S[j+1:]


def choose(S):
    for j,i in enumerate(S):
        yield i,remove(S,j)


def contractions(S):
    for j,i in enumerate(S):
        for l in range(j):
            if S[l]==neg(i):
                yield i,remove(remove(S,j),l)


def split(S):
    # Exact for the Gaussian coefficient of the first insertion only.
    for i,T in choose(S):
        rest=list(legs)
        rest.remove(i)
        pairs=set()
        for z in rest:
            p,l=neg(z),add(i,z)
            assert 0<k(p)<=81 and 0<k(l)<=81 and add(p,l)==i
            pairs.add(tuple(sorted((p,l))))
        for p,l in sorted(pairs):
            yield T+(p,l),(2 if p!=l else 1)*vertex(p,l)


def ou(S):
    # P^0_t applied to S, exponential rate, raw monomial, rational coefficient.
    yield Q(S),S,F(1)
    for i,T in contractions(S):
        assert not list(contractions(T))
        yield Q(T),T,1/q(i)
        yield Q(S),T,-1/q(i)


@lru_cache(None)
def wick(S):
    if not S:
        return F(1)
    i=S[0]
    return sum((wick(T)/q(i) for j,T in choose(S[1:]) if j==neg(i)),F(0))


def curl(i,j):
    # coefficient of (dB)_{-i,-j}.
    return 2*g*(k(i)-k(j))


@lru_cache(None)
def current(M,E):
    # Gamma(M dE) = gamma <R0^(2) dB, dM wedge dE>.
    v=F(0)
    for i,T in choose(M):
        for j,U in choose(E):
            l=add(i,j)
            if k(l)<=81:
                v+=curl(i,j)*wick((l,)+T+U)/(q(i)+q(j)+q(l))
    return v


def static(M,E):
    # Gaussian average of D R0^(0) Q(M dE), Q = <dB,R0^(2)d(.)>.
    assert tuple(sorted(M+E))==tuple(sorted(legs))
    assert current(M,E)==0
    v=F(0)
    for i,T in choose(M):
        for j,U in choose(E):
            l=add(i,j)
            assert 0<k(l)<=81
            S=(l,)+T+U
            assert not list(contractions(S))
            for o,(p,z) in choose(S):
                assert add(p,z)==neg(o)
                v+=curl(i,j)*2*vertex(neg(p),neg(z))/(q(p)*q(z)*Q(S)*Q(legs))
    return v


# Signed rational intervals (lo,hi).
def plus(x,y):
    return x[0]+y[0],x[1]+y[1]


def times(x,y):
    t=[a*b for a,b in product(x,y)]
    return min(t),max(t)


def scale(x,a):
    return times(x,(a,a))


@lru_cache(None)
def simplex(rates,m):
    # E_n(rates, mh)/(mh), complete homogeneous series integrated on simplex.
    t=m*h
    n=len(rates)
    H=[F(1)]+[F(0)]*(N+1)
    for u in rates:
        assert u>=0
        for i in range(1,N+2):
            H[i]+=u*H[i-1]
    series=[(-1)**i*H[i]*t**(i+n-2)/factorial(i+n-1) for i in range(N+2)]
    L=sum(series[:-1])
    U=L+series[-1]
    assert N%2==1 and U>=L
    return L,U


@lru_cache(None)
def temporal(left,right):
    # right=(Q(F),) implements (exp(-tQ)-1)/t via -Q E_2(0,Q;t)/t.
    w=(F(0),F(0))
    base=len(right)==1
    rates=(F(0),right[0]) if base else right
    for u,v in product(range(1,4),repeat=2):
        if W[u-1][v-1]:
            s=times(simplex(left,u),simplex(rates,v))
            w=plus(w,scale(s,W[u-1][v-1]*(-right[0] if base else 1)))
    origin=F(int(len(left)==2))*(-right[0] if base else 1)
    return origin,w


def compute():
    # Group rates before the time sum. This preserves the signs of every arm.
    cols=defaultdict(lambda:defaultdict(F))
    def charge(name,k1,k2,b):
        if b:
            cols[name][tuple(sorted(k1)),tuple(sorted(k2))]+=b
    for E,G,J,weight in pairs():
        M=G+J
        q0=Q(M),Q(E)
        w=Q(J),
        charge('stationary',q0,w,weight*static(M,E))
        for O,z in split(E):
            charge('resolvent',q0,w,weight*z*current(M,O)/Q(legs))
            for rate,S,y in ou(O):
                charge('early',q0+(rate,),w,weight*z*y*current(M,S))
        for O,z in split(M):
            charge('resolvent',q0,w,weight*z*current(O,E)/Q(legs))
            for rate,S,y in ou(O):
                charge('middle',q0+(rate,),w,weight*z*y*current(S,E))
        for O,z in split(J):
            for rate,S,y in ou(O):
                for after,T,x in ou(G+S):
                    charge('late',(Q(E),after),w+(rate,),weight*z*y*x*current(T,E))
    table={}
    for name,col in cols.items():
        origin=F(0)
        interval=F(0),F(0)
        for (left,right),b in col.items():
            z,w=temporal(left,right)
            origin+=b*z
            interval=plus(interval,scale(w,b))
        table[name]=origin,interval
    def subtotal(names):
        z=F(0)
        w=(F(0),F(0))
        for name in names:
            i,j=table[name]
            z+=i
            w=plus(w,j)
        return z,w
    table['propagation']=subtotal(['early','middle','late'])
    table['total']=subtotal(['propagation','resolvent','stationary'])
    P=table['total'][0]
    expected=-F('.72')*sum(2*vertex(neg(p),neg(z))/(q(p)*q(z)) for _,(p,z) in
                        choose((add(a,d),c,d)))/Q((add(a,d),c,d))
    assert P==expected
    return table


def fmt(x,high):
    t=10**23
    p=-((-x*t)//1) if high else (x*t)//1
    return ('-' if p<0 else '')+str(abs(p)//t)+'.'+str(abs(p)%t).zfill(23)


def interval(x):
    return [fmt(x[0],False),fmt(x[1],True)]


def report():
    table=compute()
    out={'scope':'formal second coefficient only. Full target has uncontrolled physical residuals',
         'mass':str(mass),'center':str(beta),'drive':str(g),'h':str(h),'series_orders':[N,N+1]}
    out['prices']={name:dict(origin=interval((z,z)),finite=interval(w),
                             delta_finite_minus_origin=interval(plus(w,(-z,-z))))
                     for name,(z,w) in table.items()}
    return out


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
