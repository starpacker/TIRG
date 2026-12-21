"""Stationary two-observable wedge. Orbit-averaged power moments and prediction."""
from fractions import Fraction as R
from collections import Counter
from pathlib import Path
from math import prod,factorial as fac,ceil,isqrt
from functools import cache
from itertools import product,permutations
import sys,json
here=Path(__file__).resolve().parent
def load(p):return json.loads((here.parent/p).read_bytes())
sig=R(load('density_mark_center/mass_checked.json')['sigma'])
data=load('density_history_filter/moments.json')['1']
h=R('.004')
q=(R('11.974'),R('47.974'),R('20.974'))
a,c,d=range(3)
alpha=q[c];beta=q[a]+2*q[d]
s=(R(747662,10**9),R(223659,10**9),R(438392,10**9))
def root(x,n=2):
    assert x>=0
    if x==0:return R()
    k=10**23
    y=k**n*x
    if n==2:
        m=isqrt(y.numerator//y.denominator)
        return R(m+(m*m<y),k)
    l=0;u=k
    while u**n<y:u*=2
    while l+1<u:
        v=(l+u)//2
        if v**n>=y:u=v
        else:l=v
    return R(u,k)
def out(x):
    z=10**21
    m=ceil(x*z);return '%d.%021d'%(m//z,m%z)
def exp(z):
    assert 0<z<1
    l=sum((-z)**j/fac(j)for j in range(20))
    return l,l+z**20/fac(20)
def J(z,t=h):return (1-exp(z*t)[0])/z
axes=((1,0,0),(1,2,0),(-1,-1,0))
pattern=Counter()
for P,S in product(permutations(range(3)),product((1,-1),repeat=3)):
    def rot(k):return tuple(x*k[i]for i,x in zip(P,S))
    pattern[tuple(rot(k)==k or rot(k)==tuple(-i for i in k)for k in axes)]+=1
assert sum(pattern.values())==48
class Poly:
    def __init__(self,P):
        self.data={k:v for k,v in P.items()if v}if isinstance(P,dict)else {(0,0,0):R(P)}
    def __add__(self,other):
        if not isinstance(other,Poly):other=Poly(other)
        c=Counter(self.data);c.update(other.data);return Poly(c)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return y+(-self)
    def __mul__(self,other):
        if not isinstance(other,Poly):other=Poly(other)
        c=Counter()
        for k,x in self.data.items():
            for j,y in other.data.items():c[tuple(i+l for i,l in zip(k,j))]+=x*y
        return Poly(c)
    __rmul__=__mul__
    def __truediv__(self,other):return self*(R(1)/other)
    def __pow__(self,n):
        assert n>=0
        x=Poly(1)
        for _ in range(n):x=x*self
        return x
    def gaussian(self):return sum(x*moment(k)for k,x in self.data.items())
    def var(self):return sum(x*y*cov(k,j)for k,x in self.data.items()for j,y in self.data.items())
    def upper(self):return self.gaussian()+sig*root(self.var())
    def lower(self):return self.gaussian()-sig*root(self.var())
@cache
def moment(k):return prod(fac(i)/x**i for i,x in zip(k,q))
@cache
def cov(k,j):
    v=sum(n*(prod(fac(x+y)if same else fac(x)*fac(y)for x,y,same in zip(k,j,P))-prod(fac(x)*fac(y)for x,y in zip(k,j))) for P,n in pattern.items())
    return R(v,48)/prod(z**(x+y)for x,y,z in zip(k,j,q))
A,C,D=[Poly({tuple(int(i==j)for j in range(3)):R(1)}) for i in range(3)]
g=A*D**2
H=D**2+4*A*D
V=s[a]*D**2+4*s[d]*(s[a]+A)*D+2*s[d]**2*(s[a]+A)
def mixed(U,W):
    u=U.gaussian();w=W.gaussian()
    y=root(((W-w)**2).gaussian()/((U-u)**2).gaussian())
    return U*W+(y*(U-u)-(W-w))**2/(2*y)
La,Lc,Ld=[root(R(data[t]['norm4_squared']))for t in 'acd']
