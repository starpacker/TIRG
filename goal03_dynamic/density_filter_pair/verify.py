"""Independent four-vertex pairing, direct ordered drift coefficients."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import prod,factorial
import json
home=Path(__file__).resolve().parent
def neg(k):return tuple(-v for v in k)
def sub(k,l):return tuple(x-y for x,y in zip(k,l))
L={i:9*sum(x*x for x in i)for i in product(range(-3,4),repeat=3)if sum(x*x for x in i)<=9}
Q={k:500*f+1487 for k,f in L.items()}
def words(k,obs):
    D=Counter()
    for i in Q:
        j=sub(k,i)
        if j in Q:
            forward=-F(18,100)*sum(x*y for x,y in zip(i,j))-F(103,250)
            mean=F(sum((sum(L[u] for u in (i,j,k))-2*L[v])*Q[v]for v in (i,j,k)),100*sum(Q[v]for v in (i,j,k)))-F(103,250)
            D[tuple(sorted((i,j))),1]+=forward
            D[tuple(sorted((i,j))),-1]+=2*mean-forward
        for b in Q:
            a=sub(j,b)
            if a in Q:
                for sign in (-1,1):D[tuple(sorted((i,b,a))),sign]-=F(1,6)
    z=[{},{}]
    for (W,s),v in D.items():
        H=tuple(x for x in W if x not in obs);Y=tuple(x for x in W if x in obs)
        z[s>0].setdefault(H,{})[Y]=v
    return z
def joined(f,g):
    W=Counter()
    for H,A in f.items():
        if not H:continue
        I=tuple(sorted(neg(i)for i in H))
        if I not in g:continue
        weight=prod(F(500,Q[p])for p in H)*prod(factorial(n)for n in Counter(H).values())
        for X,x in A.items():
            for Y,y in g[I].items():
                W[X,Y,sum(Q[p]for p in H)]+=x*y*weight
    return W
@lru_cache(None)
def pair(pts):
    if not pts:return Counter({0:F(1)})
    out=Counter()
    h,x=pts[0]
    for i,(g,y)in enumerate(pts):
        if g==h or y!=neg(x):continue
        rate=(g-h)%2*Q[x]
        for k,w in pair(pts[1:i]+pts[i+1:]).items():out[k+rate]+=w*F(500,Q[x])
    return out
def square(W):
    v=Counter()
    for (A,B,a),x in W.items():
        if not x:continue
        for (C,D,b),y in W.items():
            if not y:continue
            p=tuple((i,z if i<2 else neg(z))for i,H in enumerate((A,B,C,D))for z in H)
            for q,f in pair(p).items():v[q+a+b]+=x*y*f
    return v
@lru_cache(None)
def kernel(k):
    # Integral in dimensionless time, expand about the late endpoint and bound exp by a reciprocal.
    r=F(k,31250);assert 0<=r<12
    e=g=F();a=F(1)
    for j in range(95):
        e+=a;g+=a/(j+2)
        a*=r/(j+1)
    tail=a/(1-r/96)
    return g/(125*(e+tail)),(g+tail)/(125*e)
def run(cam):
    ref=json.loads((home/'checked.json').read_bytes())[cam]
    plus=((1,0,0),(-1,-1,0),{'A':(1,2,0),'B':(2,1,0)}[cam])
    axes=plus+tuple(neg(k)for k in plus)
    drift={k:words(k,axes)for k in axes}
    G={i:Counter()for i in ['known','mixture','odd']}
    for k in axes:
        for j in axes:
            a,b=drift[k];c,d=drift[j]
            p=joined(a,d);n=joined(b,c)
            G['known'].update(square(p))
            odd=Counter(p);odd.subtract(n)
            G['odd'].update({r:x/4 for r,x in square(odd).items()})
            m=Counter(p);m.update(n)
            for X,x in b.get((),{}).items():
                for Y,y in d.get((),{}).items():
                    m[X,Y,0]-=(x-a[()][X])*(y-c[()][Y])/2
            G['mixture'].update({r:x/4 for r,x in square(m).items()})
    G['net']=Counter(G['known']);G['net'].subtract(G['mixture'])
    for name,p in G.items():
        a=F();b=F()
        for k,v in p.items():
            lo,hi=kernel(k)
            if v<0:lo,hi=hi,lo
            a+=v*lo;b+=v*hi
        assert F(ref[name]['history'][0])<=a<=b<=F(ref[name]['history'][1])
        assert 0<=F(ref[name]['initial'])-sum(p.values())<F(1,10**21)
        print(cam,name,float(a),flush=True)
if __name__=='__main__':
    for cam in 'AB':run(cam)
