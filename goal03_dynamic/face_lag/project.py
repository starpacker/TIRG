"""Project signed drift boundaries to the common remaining lag, degree 20."""
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from math import ceil
import sys,json
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/x) for x in ('free_mean','linked_lag')]
import inputs
import subcell as sub
from weight import m,configure,load
from inputs import module
tr=m.t
k=tr.kk
h=m.h
q=m.q
order='acd'
assert __debug__ and m.N==k.N==tr.N+2==20
def floor(x,S=10**36):return F((S*x)//1,S)
def up(x,S=10**30):return F(ceil(S*x),S)

def raw_middle():
    mid=defaultdict(Counter)
    rates=tr.rates
    for (j,T),P in tr.raw().items():
        for l in range(j+1):
            for n in range(l,j+1):
                if not any(l<u<=n for u in T):continue
                early=[a for a,u in enumerate(T) if 0<=u<=l]
                late=[a for a,u in enumerate(T) if u<0 or u>n]
                a=sum(rates[x] for x,u in enumerate(T) if u<0)
                d=sum(rates[x]*(l-T[x]) for x in early)
                d+=sum(rates[x]*((T[x] if T[x]>=0 else j)-n) for x in late)
                for i in early:
                    for b in late:
                        pair='acdd'[i]+'acdd'[b]
                        rem=tuple(sorted((min(x,2),-1 if x in late else max(0,u-l))
                                         for x,u in enumerate(T) if x not in (i,b)))
                        tr.merge(mid[pair,rem,j-l,n-l],P,h*h,-d,-a)
    return mid

def rates(row):
    i,j=row['pair']
    R=q[i]+sum(q[order[b]] for b,u in row['rem'] if u==0)
    B=q[j]+sum(q[order[b]] for b,u in row['rem'] if u<0)
    P=R+sum(q[order[b]] for b,u in row['rem'] if u>0)
    assert P+B==m.Q
    return R,B,P

def middle(row,raw,original):
    # v is eliminated by a difference of exponentials.
    R,B,P=rates(row)
    R,B,P,Q=[int(x*1000) for x in (R,B,P,m.Q)]
    D=tr.D
    p,n=row['x'],row['t']
    test=Counter()
    for a,c in ((0,F(D*D,R*B)),(-R,-F(D*D,R*B))):
        tr.merge(test,raw,c,a+(B if p>n else 0),0 if p>n else B)
        tr.merge(test,raw,-c,a)
    assert test==original
    W0=n*P-sum(tr.rates[b]*u for b,u in row['rem'] if u>0)
    result={}
    error=F()
    for wrap in range(1+int(p>n)):
        # u-w=r-wrap. u ranges r..1 if wrap=0 and 0..r if wrap=1.
        poly=Counter()
        for (t,b,a),coef in raw.items():
            if not coef:continue
            assert a==0 and b+Q>0
            f=coef*F(D*D,2*R*(b+Q))
            for shift,s in ((0,f),(-2*R,-f)):
                c=t+W0+shift+Q*wrap
                if not wrap:
                    poly[c+b+Q,-Q,0]+=s
                    poly[c,b,0]-=s
                else:
                    poly[c,b,0]+=s
                    poly[c,-Q,0]-=s
        a,e=k.powers(poly)
        result[p-n-wrap]=[F(sum(x*y for x,y in zip(a,v)),k.S*k.M) for v in k.C]
        error+=e
    return result,error

@cache
def expo(r):
    v=int(r*1000)
    assert v==r*1000 and v>=0
    return F(k.exp0(v),k.S)

def triangle(row,a,epsilon):
    R,_,P=rates(row)
    assert R==P
    hy=row['kind']=='t_high'
    n=row['t']
    J=expo(R*n)
    L=expo(R)
    c=[F() for _ in range(21)]
    for (i,j),v in a.items():
        x=v*J/380
        c[j]+=x*(20-j+(L-1)*(i+1))
        c[j+1]+=x*(j+1)*(L if hy else 1)
    assert max(J,L)<8
    err=(sum(map(abs,a.values()))/380)*(F(40,k.S)+(J+F(2,k.S))*(L+F(2,k.S))*(R*h)**2/8)
    err+=epsilon*(expo(R*(n+1))+F(2,k.S))/2
    return {row['x']-n-int(hy):c[::-1] if hy else c},err

def affine(params,b,u,A,mul,e,err):
    c=[F(params.get(key,0),m.scale) for key in b]
    val={k:x-mul*sum(y*z for y,z in zip(A[k],c)) for k,x in u.items()}
    return val,e+err*max(map(abs,c))

def blocks(pr,params):
    rows=load('collapse/two')['rows']
    alone,mid=tr.pieces()
    table=tr.faces(alone)
    raw=raw_middle()
    assert set(mid)==set(raw)
    faces={n:affine(params,*values) for n,*values in m.pairrows(pr) if values[0]}
    assert len(faces)==3*45
    for n,t in enumerate(rows):
        key=t['pair'],tuple(map(tuple,t['rem'])),t['x'],t['t']
        if t['kind']=='middle':
            c,e=middle(t,raw[key],mid[key])
            yield t,c,e,None
        else:
            key=(*key,t['kind']=='x_high')
            if n in faces:
                b=[faces[n+off] for off in (0,344,688)]
                assert all(b[0][0][k]-b[1][0][k]==x for k,x in b[2][0].items())
            else:
                u,d,err=tr.coefficients(table[key])
                b=[({k:F(v,d) for k,v in u.items()},err)]
            c,e=triangle(t,*b[0])
            yield t,c,e,b
