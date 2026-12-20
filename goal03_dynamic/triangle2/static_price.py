"""Real-generator static insertions on the full Fourier ball. No draws or trajectories.

Run in repository root. Only stdout is emitted, except --coefficients which writes the
compressed reproducibility table beside this script. Exact signed integer enclosures.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, permutations, combinations_with_replacement
from math import factorial, isqrt, prod
from pathlib import Path
import gzip, sys, json
import finite as f

assert __debug__
HERE=Path(__file__).resolve().parent
DEN=10**24
SQR=10**60
ball=tuple(z for z in product(range(-3,4),repeat=3) if f.k(z)<=81)
idof={z:j for j,z in enumerate(ball)}
assert len(ball)==123 and all(idof[f.neg(z)]==122-j for j,z in enumerate(ball))
K=tuple(map(f.k,ball))
q=tuple(map(f.q,ball))
qm=tuple(int(1000*x) for x in q)
assert all(F(y,1000)==x for x,y in zip(q,qm))
sums=tuple(tuple(idof.get(f.add(i,j)) for j in ball) for i in ball)
e1=f.mass-1-(f.beta**2+sum(1/y for y in q))/2
one=F(1)
names=('stationary','resolvent','early','middle','late','trial_static','trial_contraction')
sig=f.Q(f.legs)


def index(S):
    return tuple(sorted(idof[i] for i in S))


def Q(S):
    return F(sum(qm[i] for i in S),1000)


@lru_cache(None)
def D(i):
    """Centered drift difference, Wick basis, for a nonzero output."""
    assert i!=61
    rows=[((i,),e1)]
    for j in range(123):
        t=sums[i][122-j]
        if t is not None and j<=t:
            rows.append(((j,t),(1 if j==t else 2)*f.vertex(ball[j],ball[t])))
    for j,l in combinations_with_replacement(range(123),2):
        t=idof.get(f.add(f.add(ball[i],ball[122-j]),ball[122-l]))
        if t is not None and t>=l:
            rows.append(((j,l,t),-F(1,6 if j==t else 2 if j==l or l==t else 1)))
    return tuple(rows)


@lru_cache(65536)
def join(A,B):
    """Wick multiplications by all partial matchings across two Wick blocks."""
    if not A or not B:
        return ((A+B,one),)
    if len(A)>len(B):
        return join(B,A)
    i=A[0]
    if len(A)==1:
        out=[(tuple(sorted(A+B)),one)]
        if 122-i in B:
            m=B.index(122-i)
            out.append((f.remove(B,m),B.count(122-i)/q[i]))
        return tuple(out)
    out=[(tuple(sorted((i,)+X)),y) for X,y in join(A[1:],B)]
    if 122-i in B:
        T=f.remove(B,B.index(122-i))
        out.extend((X,B.count(122-i)*y/q[i]) for X,y in join(A[1:],T))
    return tuple(out)


@lru_cache(None)
def insert(T):
    out=[]
    for i,Z in f.choose(T):
        for P,w in D(i):
            for O,y in join(P,Z):
                out.append((O,w if y==1 else w*y))
    return tuple(out)


@lru_cache(65536)
def form(M,E):
    """Terms of Q(M dE). M and E each denote a Wick monomial."""
    out=[]
    for i,T in f.choose(M):
        for j,U in f.choose(E):
            x=sums[i][j]
            if x is None or K[i]==K[j]:
                continue
            for O,y in join(T,U):
                w=F(40*(K[i]-K[j]),qm[i]+qm[j]+sum(qm[k] for k in O))
                if y!=1:
                    w*=y
                for R,z in join((x,),O):
                    out.append((R,w if z==1 else w*z))
    return tuple(out)


@lru_cache(None)
def delta(left,right):
    z,w=f.temporal(tuple(sorted(left)),tuple(sorted(right)))
    return ((w[0]-z)*DEN//1,-((z-w[1])*DEN//1))


def price():
    rows={}
    count=[0]*len(names)
    def add(arm,term,t,b):
        if not b:
            return
        c=rows.get(term)
        if c is None:
            c=rows[term]=[0]*(2*len(names))
        L,U=t if b>0 else t[::-1]
        c[2*arm]+=L*b.numerator//b.denominator
        c[2*arm+1]-=(-U*b.numerator)//b.denominator
        count[arm]+=1
    for E,G,J,w in f.pairs():
        E,G,J=map(index,(E,G,J))
        M=tuple(sorted(G+J))
        e,m,j=Q(E),Q(M),Q(J)
        t0=delta((e,m),(j,))
        assert e+m==sig
        # S = D R0 Q(alpha0).
        for i,T in f.choose(M):
            for l,U in f.choose(E):
                x=sums[i][l]
                if x is None or K[i]==K[l]:
                    continue
                O=tuple(sorted((x,)+T+U))
                k=w*F(K[i]-K[l],25)/(sig*Q(O))
                for R,z in insert(O):
                    add(0,R,t0,k*z)
        # Exposure derivative arm and resolvent acting on E.
        for O,z in insert(E):
            t=delta((e,m,Q(O)),(j,))
            b=w*z
            for R,v in form(M,O):
                y=b*v
                add(1,R,t0,y/sig)
                add(2,R,t,y)
        # Outer scalar arm and resolvent acting on M.
        for O,z in insert(M):
            t=delta((e,m,Q(O)),(j,))
            b=w*z
            for R,v in form(O,E):
                y=b*v
                add(1,R,t0,y/sig)
                add(3,R,t,y)
        # Late arm acts before multiplication by G.
        for O,z in insert(J):
            r=Q(O)
            for T,y in join(G,O):
                t=delta((e,Q(T)),(j,r))
                b=w*z*y
                for R,v in form(T,E):
                    add(4,R,t,b*v)
    # The alternative quadratic trial in energy/ has no dc wedge dd component.
    # It uses origin-minus-finite, so negate both coefficients in this file.
    trial=json.loads((HERE.parent/'energy'/'trial.json').read_bytes())
    for name,M,i,j in [('x',(f.c,f.d),f.a,f.d),('y',(f.d,f.d),f.c,f.a)]:
        M=index(M)
        i,j=idof[i],idof[j]
        lo,hi=map(F,trial[name])
        t=(-hi*DEN//1,-(lo*DEN//1))
        O=tuple(sorted(M+(sums[i][j],)))
        for R,z in insert(O):
            add(5,R,t,z*F(K[i]-K[j],25)/Q(O))
        for l,u,sign in [(i,j,1),(j,i,-1)]:
            for P,b in D(l):
                for T,y in join(P,M):
                    for R,z in form(T,(u,)):
                        add(6,R,t,sign*b*y*z)
    return rows,count


def rotations():
    mats=[]
    for l in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            mats.append(tuple(idof[tuple(signs[j]*k[l[j]] for j in range(3))] for k in ball))
    assert len(set(mats))==48
    return mats


def orbits(rows):
    G=rotations()
    out={}
    for M,v in rows.items():
        assert len(M)<=5 and all(sum(ball[i][j] for i in M)==0 for j in range(3))
        orbit={tuple(sorted(A[i] for i in M)) for A in G}
        rep=min(orbit)
        if rep not in out:
            out[rep]=[len(orbit)]+v
        else:
            assert out[rep][0]==len(orbit)
            for j,b in enumerate(v):
                out[rep][j+1]+=b
    return out


@lru_cache(None)
def weights(rates,mult):
    # Product prod_i(1000+qm_i t) divided by prod_i qm_i, with multiplicity.
    t=[mult]
    for v in rates:
        t=[1000*t[0]]+[1000*t[i]+v*t[i-1] for i in range(1,len(t))]+[v*t[-1]]
    return tuple((x,factorial(j)*prod(rates)) for j,x in enumerate(t))


def ceil_sqrt(x):
    k=isqrt(x)
    return k if k*k==x else k+1


def fmt(z,sign=1):
    u=10**20
    j=(sign*z*u)//1
    k=sign*j
    return ('-' if k<0 else '')+str(abs(k)//u)+'.'+str(abs(k)%u).zfill(20)


def budget(table):
    W=F(json.loads((HERE.parent/'ten'/'radii.json').read_bytes(),parse_float=str)['W']['6'])
    assert W==F('.4762')
    groups={t:(i,) for i,t in enumerate(names)}
    groups.update(propagation=(2,3,4),canonical_QA=(1,2,3,4),total=(0,1,2,3,4),
                  trial_QA=(2,3,4,6),trial_total=(2,3,4,5,6))
    cert=f.compute()
    out={}
    for name,group in groups.items():
        norm=[0]*6
        peak=0
        for M,(size,*v) in table.items():
            lower=sum(v[2*i] for i in group)
            upper=sum(v[2*i+1] for i in group)
            assert lower<=upper
            if not M:
                L,U=F(lower,DEN),F(upper,DEN)
                continue
            peak=max(peak,upper-lower)
            bound=max(abs(lower),abs(upper))
            numer=bound*bound*(SQR//(DEN*DEN))
            H=weights(tuple(sorted(qm[i] for i in M)),prod(factorial(m) for m in Counter(M).values()))
            for j,(a,b) in enumerate(H):
                norm[j]+=-((-numer*a)//(b*size))
        if name in cert or name=='trial_total':
            origin,window=cert['total' if name=='trial_total' else name]
            assert L<=window[0]-origin<=window[1]-origin<=U
        costs=[]
        for j in range(1,6):
            factor=F('1.317') if j==4 else F(1)
            costs.append(F(ceil_sqrt(norm[j]),10**30)*factor*W**j)
        err=sum(costs)
        out[name]=dict(gaussian=[fmt(L),fmt(U,-1)],change_by_order=[fmt(c,-1) for c in costs],
                       change_upper=fmt(err,-1),physical_static=[fmt(L-err),fmt(U+err,-1)],
                       peak_width_units=peak)
    return out


def main():
    rows,count=price()
    table=orbits(rows)
    if '--coefficients' in sys.argv:
        data={'modes':ball,'unit':'1e-24','columns':names,
              'rows':[[M,*table[M]] for M in sorted(table,key=lambda M:(len(M),M))]}
        raw=json.dumps(data,separators=(',',':')).encode('ascii')
        (HERE/'coefficients.json.gz').write_bytes(gzip.compress(raw,mtime=0))
    return dict(target='finite minus origin. Static polynomial in Eq. (1) only. Two dynamic terms remain.',
                emitted=count,ungrouped=len(rows),orbits_by_degree=sorted(Counter(len(M) for M in table).items()),
                budget=budget(table))


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
