"""Bound the signed densities in each history between their zeros.
Quadratics are tested with Bernstein coefficients on dyadic y intervals."""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import factorial
import json
from cuts import collect,omega,q,expbounds,rate_unit,shown,integ

STEP=10**55
assert __debug__ and factorial(47)>STEP

@lru_cache(None)
def E(rate,y):
    # Horner evaluation of exp(-rate*y/250000). All inputs in [0,1].
    x=F(rate,rate_unit)*y
    assert 0<=x<=1
    a,b=x.numerator,x.denominator
    l=h=STEP
    for j in range(46,0,-1):
        l,h=STEP-(a*h+b*j-1)//(b*j),STEP-(a*l)//(b*j)
    # The 46th even-order polynomial is an upper bound.
    # Since the exact rational 47! > 10^55, subtract one quantum on the lower side.
    return F(l-1,STEP),F(h,STEP)

def scale(c,val):
    x,y=val
    return (x*c,y*c) if c>=0 else (y*c,x*c)
def add(*terms):
    return tuple(map(sum,zip(*terms)))
def product(U,V):
    lo,hi=V
    a,b=scale(lo,U)
    x,y=scale(hi,U)
    return min(a,x),max(b,y)
def maxabs(interval):return max(map(abs,interval))
def mod(interval):
    lo,hi=interval
    return max(0,lo,-hi),maxabs(interval)
def sign(a):
    l,h=a
    return 1 if l>0 else -1 if h<0 else 0

def poly(terms,r):
    C=[Counter() for _ in range(3)]
    for (a,b),c in terms.items():
        k,s=divmod(b-r,omega)
        assert not s and 0<=k<=2
        C[k][a]+=c
    def reduce(T):
        l=h=F()
        for a,v in T.items():
            x,y=scale(v,expbounds(a))
            l+=x
            h+=y
        return l,h
    # Rewrite A+B exp(-omega*y)+C exp(-2 omega*y)
    # in u=1-exp(-omega*y), combining rationally before enclosing.
    def coeff(weights):
        d=Counter()
        for w,row in zip(weights,C,strict=True):
            for a,v in row.items():d[a]+=w*v
        return reduce(d)
    return (coeff((1,1,1)),coeff((0,-1,-2)),coeff((0,0,1))),list(map(reduce,C))

def certify(key,terms):
    j,w=key
    r=sum(v for v,t in zip(q,w) if t==-1)
    (a,b,c),C=poly(terms,r)
    def primitive(y):
        return add(*(scale(-F(rate_unit,r+omega*k),product(z,E(r+omega*k,y)))
                        for k,z in enumerate(C)))
    def at(t):return add(a,scale(t,b),scale(t*t,c))
    def cover(l,h,depth):
        u=1-E(omega,l)[1]
        v=1-E(omega,h)[0]
        assert 0<=u<v
        bern=[at(u),at(v),add(a,scale((u+v)/2,b),scale(u*v,c))]
        if all(x[0]>=0 for x in bern):return [(l,h,1,0)]
        if all(x[1]<=0 for x in bern):return [(l,h,-1,0)]
        if depth==35:
            assert sign(at(u))*sign(at(v))==-1
            assert sign(add(b,scale(2*u,c)))*sign(add(b,scale(2*v,c)))==1
            return [(l,h,0,(h-l)*max(map(maxabs,bern)))]
        mid=(l+h)/2
        return cover(l,mid,depth+1)+cover(mid,h,depth+1)

    pieces=[]
    for i,t,s,eps in cover(F(),F(1),0):
        if pieces and s and pieces[-1][2]==s:pieces[-1]=(pieces[-1][0],t,s,eps)
        else:pieces.append((i,t,s,eps))
    roots=[]
    integral=(F(),F())
    for i,t,s,eps in pieces:
        if not s:
            roots.append([str(j+1-t),str(j+1-i)])
            y=F(),eps
        else:
            y=scale(s,add(primitive(t),scale(-1,primitive(i))))
            assert y[0]>0
        integral=add(integral,y)
    assert integral[1]-integral[0]<F('1e-19')
    signs=[s for _,_,s,_ in reversed(pieces) if s]
    assert len(signs)==1+len(roots) and len(roots)<=2
    assert all(a*b==-1 for a,b in zip(signs,signs[1:]))
    return integral,dict(cell=j,history=w,roots_x=sorted(roots),signs_x=signs,absolute=shown(integral))

def main():
    groups=collect()
    cuts=[]
    cells=[]
    for j in range(4):
        n=0
        z=(F(),F())
        total=(F(),F())
        for key,terms in groups.items():
            if key[0]!=j:continue
            v,record=certify(key,terms)
            cuts.append(record)
            total=add(total,v)
            n+=len(record['roots_x'])
            z=add(z,integ(terms,0,1))
        cells.append(dict(cell=j,roots=n,signed=shown(z),absolute=shown(total)))
    return dict(cells=cells,groups=cuts)

if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))
