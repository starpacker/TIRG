"""Degree ten, five centered zero leaves. Rational exponent tables, in J units."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product, permutations, combinations
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from goal03_sigma.propagation import weights, legs, modes, zero, dot, neg, total
assert __debug__
D, h, omega = 250000, F(1,250), 5948
def q(k):return 2974 + 9000*dot(k,k)
Q = tuple(map(q,legs))
assert Q == (11974,47974,20974,20974)
slots = range(4)
def add(p, src, scale=1, t=0, b=0):
    for (z,a),v in src.items():p[z+t,a+b] += v*scale
    return p
def mul(p,q):
    dst = Counter()
    for (t,b),v in p.items():add(dst,q,v,t,b)
    return dst

@cache
def I(a,L):
    # integral exp(-a s/D), s=0..L-u. L=0 denotes an inactive leg only.
    assert a and L>=0
    return Counter({(0,0): F(D,a), (-a*L,a): -F(D,a)}) if L else Counter()

@cache
def triangle(a,b,x,y):
    # integral exp(-(a s+b r)/D), 0<r<s<x-u, r<y-u.
    assert a*b*(a+b) and min(x,y)>0
    if x>y:
        return add(mul(I(a,x), I(b,y)), triangle(b,a,y,x), -1)
    return add(add(Counter(),I(a,x),F(D,b)),I(a+b,x),-F(D,b))

@cache
def shapes(lengths,L,delta):
    # Compare the first and the second variational equations with explicit
    # time-ordered integrals at every allowed choice of active lengths.
    S,H = Counter(),Counter()
    n = len(lengths)
    assert L in lengths
    for l in lengths:
        add(S,I(omega,l))
        add(H,mul(I(omega,l),I(omega,l)),F(1,12))
    add(H,mul(S,S),F(1,8))
    B = add(Counter(),mul(S,I(delta,L)),F(1,4))
    add(B,I(delta,L),F(D,3*omega))
    add(B,I(delta+omega,L),-F(D,3*omega))
    T,U = Counter(),Counter()
    for x in lengths:
        for y in lengths:add(T,triangle(omega,omega,x,y),F(1,4))
        add(T,triangle(omega,omega,x,x),F(1,6))
        add(U,triangle(delta,omega,L,x),F(1,4))
        add(U,triangle(omega,delta,x,L),F(1,4))
    add(U,triangle(delta,omega,L,L),F(1,3))
    assert H==T and B==U
    return add(H,B,n+2)

def cut(t,j,i,delta,w):
    # j=-1 denotes the preparation range, with x=u<=0 and all legs active.
    d = min(t)
    assert d==0 and j>=-1 and t[i]>j
    # Origin x=-1+u for j=-1, with -infinity<u<=1.
    lengths = tuple(max(0,a-j) for a in t)
    active = tuple(sorted(l for l in lengths if l))
    a = sum(l*k for l,k in zip(lengths,Q))
    b = sum(k for l,k in zip(lengths,Q) if l)
    return add(Counter(),shapes(active,lengths[i],delta),-h*w/2,-a,b)

group = tuple(product(permutations(range(3)),product((1,-1),repeat=3)))
@cache
def orbit(p):
    return tuple(tuple(p[k]*s for k,s in zip(perm,sign)) for perm,sign in group)
@cache
def canonical(labels):
    # Each label is (momentum, integer time or -1 for the cut).
    shifts = tuple((t,orbit(k)) for k,t in labels)
    return min(tuple(sorted((a[m],t) for t,a in shifts)) for m in range(48))
@cache
def pairs(k):
    table = []
    for p in sorted(modes-{zero}):
        r = total([k,neg(p)])
        if r not in modes or r==zero:continue
        assert p!=r
        if p<r:table.append((p,r,q(p)+q(r)+2974-q(k)))
    assert table
    return table
def opposites(labels):
    return sum(k==neg(l) for (k,_),(l,_) in combinations(labels,2))
def collapsed(labels):
    return canonical(tuple((k,-1) for k,_ in labels))

def table():
    W = weights()
    assert len(W)==60 and [len(pairs(k)) for k in legs]==[46,29,39,39]
    # Before cube averaging, collect words with the same active split,
    # three spectators and same two-leaf detuning.
    labels = defaultdict(Counter)
    raw = 0
    for t,w in W.items():
        for j in range(-1,max(t)):
            for i in slots:
                if t[i]<=j:continue
                other = tuple((legs[k],t[k] if t[k]<=j else -1) for k in slots if k!=i)
                raw+=len(pairs(legs[i]))
                for delta in sorted({z for p,r,z in pairs(legs[i])}):
                    add(labels[j,legs[i],other,delta],cut(t,j,i,delta,w),2)
    result = defaultdict(Counter)
    for (j,k,other,d),row in labels.items():
        for p,r,delta in pairs(k):
            if delta!=d:continue
            label = canonical(other+((p,-1),(r,-1)))
            assert total(a for a,_ in label)==zero
            assert j<0 or min(a for _,a in label if a>=0)==0
            add(result[j,label],row)
    result = {k:{z:v for z,v in p.items() if v} for k,p in result.items() if any(p.values())}
    return result,raw
