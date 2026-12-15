"""Exact Gaussian ordinary-to-Wick moments of the first GL9 insertion."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal03r18'))
import wick as wk
from collections import Counter,defaultdict
from itertools import product,combinations_with_replacement
from fractions import Fraction as F
from functools import lru_cache
from mpmath import iv
import numpy as np
from math import prod
iv.dps=62
R=iv.mpf
scale=2**82
k=wk.k
mom=wk.momentum
K=wk.orbit
def exact(x):
    x=F(x)
    return R(x.numerator)/x.denominator

def nodes(actual=False):
    """Standard [-1,1] Legendre polynomial P9 bracketing, scale to [0,1]."""
    def P(x):
        a=x*x
        return x*(315+a*(-4620+a*(18018+a*(-25740+12155*a))))
    def deriv(x):
        a=x*x
        return (315+a*(-13860+a*(90090+a*(-180180+109395*a))))/128
    t,u=np.polynomial.legendre.leggauss(9)
    if actual:
        for x,w in zip((t+1)/2,u/2):
            yield exact(float(x)),exact(float(w))
        return
    prev=-1
    for x in t:
        a,b=F(float(x))-F(1,10**9),F(float(x))+F(1,10**9)
        assert prev<a<b<1 and P(a)*P(b)<0
        prev=b
        for n in range(155):
            c=(a+b)/2
            if P(a)*P(c)>0:a=c
            else:b=c
        v=exact(a)+R([0,1])*exact(b-a)
        yield (1+v)/2,1/((1-v*v)*deriv(v)**2)

def coefficients(actual=False):
    # Terms refer to the 24 shell-labelled triads before averaging.
    h=R(1)/250
    w=[-R(i)/200 for i in (23,39,184)]
    q=[R(i)+R(9)/2 for i in K]
    sgrid=[]
    for z,u in nodes(actual):
        s=h*z
        C={a:(1-iv.exp(-(2*a+9)*s))/(R(a)+R(9)/2) for a in set(k)}
        r=R(7)/2-sum(C[a] for a in k)/2
        L=[iv.exp(-x*s) for x in q]
        eye=[w[i]*iv.exp(-q[i]*(h-s)) for i in range(3)]
        rest=[w[i]*iv.exp(-(sum(q)-q[i])*(h-s)) for i in range(3)]
        D=[]
        for i in range(3):
            j,l=(i+1)%3,(i+2)%3
            D.append(eye[i]-rest[j]*L[l]-rest[l]*L[j])
        sgrid.append((s,u,C,r,L,rest,D))
    def rounded(z):
        z=z*scale/24
        # Round via interval endpoint binary representation; verify radii.
        sign,num,ex,bc=z.a._mpi_[0]
        cand=round(F((-1)**sign*num)*F(2)**ex)
        assert abs(z-cand)<1
        return cand
    linear=sum(w[i]*(iv.exp(-q[i]*h)-iv.exp(-(sum(q)-q[i])*h)) for i in range(3))/h
    linear+=sum(u*r*sum(x*y for x,y in zip(L,D)) for s,u,C,r,L,A,D in sgrid)
    @lru_cache(None)
    def chi(i,n,d):
        return sum(u*D[i]*iv.exp(-(R(d)+R(9)*n/2)*s) for s,u,C,r,L,A,D in sgrid)
    @lru_cache(None)
    def F4(i,d):return rounded((d-K[i])*chi(i,2,d)/100)
    @lru_cache(None)
    def B5(i,d):return rounded(-chi(i,3,d)/6)
    @lru_cache(None)
    def B3(i,d):
        j,l=(i+1)%3,(i+2)%3
        return rounded(sum(u*A[i]*(C[K[l]]+C[K[j]])*iv.exp(-(d+9)*s)/2
                           for s,u,C,r,L,A,D in sgrid))
    @lru_cache(None)
    def F2(i):
        j,l=(i+1)%3,(i+2)%3
        return rounded(-sum(u*A[i]*L[i]*(C[K[l]]*(K[l]+K[i]-K[j])+C[K[j]]*(K[j]+K[i]-K[l]))/50
                            for s,u,C,r,L,A,D in sgrid))
    return rounded(linear),F2,F4,B3,B5

def raw(actual=False):
    linear,F2,F4,B3,B5=coefficients(actual)
    T=[t for t in product(*[[a for a in range(123) if k[a]==j] for j in K]) if sum(mom[a] for a in t)==0]
    assert len(T)==24
    pairs,triples=defaultdict(list),defaultdict(list)
    for a,b in combinations_with_replacement(range(123),2):
        x=wk.ids.get(mom[a]+mom[b])
        if x is not None and k[x] in K:
            pairs[x].append((a,b,1 if a==b else 2,k[a]+k[b]))
    for a,b,c in combinations_with_replacement(range(123),3):
        x=wk.ids.get(mom[a]+mom[b]+mom[c])
        if x is not None and k[x] in K:
            triples[x].append((a,b,c,1 if a==c else 3 if a==b or b==c else 6,k[a]+k[b]+k[c]))
    f2,f4,b3,b5=Counter(),Counter(),Counter(),Counter()
    count=0
    for t in T:
        b3[tuple(sorted(t))]+=linear
        count+=1
        for i,x in enumerate(t):
            y,z=t[(i+1)%3],t[(i+2)%3]
            f2[tuple(sorted((x,122-x)))]+=F2(i)
            count+=1
            for a,b,m,d in pairs[x]:
                f4[tuple(sorted((a,b,y,z)))]+=m*F4(i,d)
                b3[tuple(sorted((x,122-a,122-b)))]+=m*B3(i,d)
                count+=2*m
            for a,b,c,m,d in triples[x]:
                b5[tuple(sorted((a,b,c,y,z)))]+=m*B5(i,d)
                count+=m
    assert count<10**6
    print('ordered raw terms',count,'monomials',*[len(c) for c in (f2,f4,b3,b5)])
    return (f2,f4),(b3,b5)

def chaos(pair):
    a,b=pair
    n=wk.common
    lower=wk.lower(b)
    double=wk.lower(lower)
    for t,x in wk.lower(a).items():double[t]+=2*n*x
    for t,x in a.items():lower[t]+=n*x
    return [(double,2*n*n*scale),(lower,n*scale),(b,scale)]

def run(actual=False):
    out=[]
    print('binary64 nodes' if actual else 'ideal nodes')
    for pair in raw(actual):
        s,t=wk.moments(chaos(pair))
        assert prod(range(1,20,2)) < 32**4*2**10
        r=F(32*10**6,scale)
        s1=(wk.sqrtup(s)+r)**2
        t1=(wk.sqrtup(wk.sqrtup(t))+r)**4
        print('second dyadic',s,float(s),'upper',float(s1),'fourth upper',float(t1))
        out.append((s1,t1))
    (f2,f4),(b2,b4)=out
    assert f2<F("1.264184819e-5") and b2<F("5.774234290e-6")
    assert f4<F("9.544148e-10") and b4<F("4.975581e-9")
    return out

def check():
    import joint
    x=joint.gaussian(np.random.default_rng(5074593),3)
    u=joint.all_data(x,ns=9,nt=4,mm=4.5)[:,1:3]
    v=np.stack([sum(float(c)*prod(x[j] for j in t) for p in pair for t,c in p.items())/float(scale)
                for pair in raw(True)][::-1],axis=1)
    print('max error b,f',abs(u-v).max(0))
    assert np.max(abs(u-v))<1.e-13

if __name__=='__main__':
    run()
    run(True)
    check()
