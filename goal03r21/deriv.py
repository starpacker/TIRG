"""Exact Gaussian chaotic Gram matrices for the shifted B derivative."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product,combinations_with_replacement,combinations
from math import factorial,prod,lcm,isqrt,comb
from functools import lru_cache

grid=[p for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9]
k=[9*sum(i*i for i in p) for p in grid]
code=[i+31*j+31**2*l for i,j,l in grid]
lookup={p:i for i,p in enumerate(code)}
r=F("2.974")
b=F(".824")
g=F(".02")
q=[x+r for x in k]
D=lcm(*(x.numerator for x in q))
inv=[int(D/x) for x in q]
assert all(x*y==D for x,y in zip(q,inv))
O=(9,18,45)
legs=range(3)
default=(F(1),F(".84"),-F(".61"))
unit=3000000


def pairdown(t):
    out=Counter()
    for row,value in t.items():
        if not value:
            continue
        for i,j in combinations(range(len(row)),2):
            if row[i]+row[j]==122:
                out[row[:i]+row[i+1:j]+row[j+1:]]+=value*inv[row[i]]
    return out


def raw(drive=True):
    T=[t for t in product(*[[j for j,K in enumerate(k) if K==x] for x in O])
       if sum(code[i] for i in t)==0]
    assert len(T)==24
    pairs=defaultdict(list)
    triples=defaultdict(list)
    for i,j in combinations_with_replacement(range(123),2):
        p=lookup.get(code[i]+code[j])
        if p is None or k[p] not in O:
            continue
        c=((k[i]+k[j]-k[p])*g*int(drive)-b)*unit/2
        assert c.denominator==1
        pairs[p].append(((i,j),int(c)*(1 if i==j else 2)))
    for i,j,l in combinations_with_replacement(range(123),3):
        p=lookup.get(code[i]+code[j]+code[l])
        if p is None or k[p] not in O:
            continue
        n=1 if i==l else 3 if i==j or j==l else 6
        triples[p].append(((i,j,l),-n*(unit//6)))
    for row in legs:
        a3,a4,a5=Counter(),Counter(),Counter()
        for t in T:
            p=t[row]
            x=t[:row]+t[row+1:]
            c=-(1+k[p]+b*b/2)*unit
            assert c.denominator==1
            a3[tuple(sorted(t))]+=int(c)
            for z,c in pairs[p]:
                a4[tuple(sorted(x+z))]+=c
            for z,c in triples[p]:
                a5[tuple(sorted(x+z))]+=c
        a2=pairdown(a4)
        a0=pairdown(a2)
        a3w=pairdown(a5)
        a1=pairdown(a3w)
        assert not pairdown(a3)
        for t,c in a3.items():
            a3w[t]+=D*c
        yield [a0,a1,a2,a3w,a4,a5]


def inner(x,y,n):
    if len(y)<len(x):
        return inner(y,x,n)
    t=0
    for row,u in x.items():
        v=y.get(row,0)
        if v:
            mult=1 if len(set(row))==n else prod(factorial(m) for m in Counter(row).values())
            t+=u*v*mult*prod(inv[j] for j in row)
    return t


@lru_cache(None)
def gram(drive=True):
    blocks=list(raw(drive))
    base=24*unit
    den=[base*d for d in (2*D**2,2*D**2,D,D,1,1)]
    mu=[F(row[0][()],den[0]) for row in blocks]
    out=[]
    for n in range(6):
        H=[[F() for j in legs] for i in legs]
        for i,j in combinations_with_replacement(legs,2):
            H[j][i]=H[i][j]=F(inner(blocks[i][n],blocks[j][n],n),den[n]**2*D**n)
        out.append(H)
    return mu,out


def stats(weights=default,drive=True):
    c=tuple(map(F,weights))
    mu,H=gram(drive)
    norms=[sum(c[i]*c[j]*A[i][j] for i,j in product(legs,repeat=2)) for A in H]
    m=sum(x*y for x,y in zip(c,mu))
    assert norms[0]==m*m
    E=[sum(factorial(a)*comb(n,a)*norms[n] for n in range(a,6)) for a in range(6)]
    return m,norms,E


def run():
    m,parts,E=stats()
    assert F(".0029781580234566")<m<F(".0029781580234567")
    for i,x in enumerate((".004860394",".007399752",".006523805",".003421853",".001125542",".000209514")):
        assert E[i]<(factorial(i)*F(x))**2
    print("mean basis",*[float(t) for t in gram()[0]])
    print("mean",float(m))
    print("Wick squares",*[float(t) for t in parts])
    print("derivative squares",*[float(t) for t in E])
    print("derivative RMS",*[float(t)**.5 for t in E])
    print("Taylor RMS",*[float(t)**.5/factorial(i) for i,t in enumerate(E)])


if __name__=="__main__":
    run()
