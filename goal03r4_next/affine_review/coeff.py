"""Outward integer interval arithmetic. No W orbit tables are imported."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, factorial
from collections import Counter
from pathlib import Path
import sys,os
S=10**30
class I:
    def __init__(self,v=0,hi=None):
        if hi is None:
            x=S*F(v)
            self.a,self.b=x//1,-((-x)//1)
        else:
            self.a,self.b=v,hi
        assert self.a<=self.b
    def __neg__(self):return I(-self.b,-self.a)
    def __add__(self,t):
        y=iv(t);return I(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return t+(-self)
    def __mul__(self,t):
        y=iv(t);p=(self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b)
        return I(min(p)//S,-((-max(p))//S))
    __rmul__=__mul__
    def inv(self):
        assert self.a>0
        return I(S*S//self.b,-((-S*S)//self.a))
    def __truediv__(self,t):return self*iv(t).inv()
    def sqrt(self):
        assert self.a>=0
        return I(isqrt(S*self.a),isqrt(S*self.b)+1)
    def __float__(self):return (self.a+self.b)/(2*S)
    def __lt__(self,y):return self.b<iv(y).a
    def __gt__(self,y):return self.a>iv(y).b
def iv(x):return x if isinstance(x,I) else I(x)
waves=[v for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9]
idw={v:i for i,v in enumerate(waves)}
def rep(v):return tuple(sorted(map(abs,v)))
def key(i,j,k):return tuple(sorted((i,j,k)))
keys=list(set(map(rep,waves)))
names=list(map(rep,waves))
k0=names[61]
K={v:9*sum(i*i for i in v) for v in keys}
tri=[(i,j,idw[k]) for i,x in enumerate(waves) for j,y in enumerate(waves)
     for k in [tuple(-a-b for a,b in zip(x,y))] if k in idw]
ordered=[tuple(names[t] for t in e) for e in tri]
edges=set(key(*e) for e in ordered)
assert len(edges)==53
def rec():
    q={v:K[v]+I('2.67010586735269') for v in keys}
    p=I('.94');h=I('.001')
    a={v:(1-2*h*q[v]).sqrt() for v in keys}
    # One fixed vector per orbit. Every shell is distinguished by all three sorted components.
    nbr={v:[(names[i],names[k]) for i,j,k in tri if waves[j]==v] for v in keys}
    def f(i,j,k):return I('.01')*(K[i]+K[j]-K[k])
    C=sum(f(i,j,k)/q[i] for i,j,k in ordered if k==k0)
    W={v:I(0) for v in edges}
    A=I(0)
    D={v:I(0) for v in keys}
    F0={}
    for i,j,k in edges:
        F0[i,j,k]=sum(a[x]*a[y]*q[z]*f(x,y,z)/3 for x,y,z in ((i,j,k),(j,k,i),(k,i,j)))
    for _ in range(48):
        m={};M={}
        for j in keys:
            vs=[]
            for i,k in nbr[j]:
                u=3*W[key(i,j,k)]
                v=f(i,j,k)-u
                vs.append((v/q[i],4*u*v/q[i]+((C-A)*u+A*v if k==k0 else I())))
            m[j]=sum(a1 for a1,_ in vs)
            M[j]=sum(a2 for _,a2 in vs)
        W={(i,j,k):w+p*((a[i]*a[j]*a[k]-1)*w+h*(F0[i,j,k]+I('.83')*(C-A+2*(m[i]+m[j]+m[k]))/6))
           for (i,j,k),w in W.items()}
        D={v:D[v]-p*h*(2*q[v]*D[v]+I('.9')*M[v]) for v in keys}
        A=A+p*((a[k0]-1)*A+h*(q[k0]*C+I('.83')*sum(m[j]/q[j] for j in names)))
    L=A-sum(3*W[key(i,j,k)]/q[i] for i,j,k in ordered if k==k0)
    z=A*A/q[k0];off=-sum(D[j]/q[j] for j in names)
    ca=[I() for _ in waves]
    for (i,j,k),(x,y,z0) in zip(ordered,tri):
        w=W[key(i,j,k)]
        z+=6*w*w/q[i]/q[j]/q[k]
        if k==k0 and i!=k0:assert 3*w<I('.03133')
        if 61 not in [x,y,z0]:
            ca[x]+=w*w/(K[i]+I('1.6'))/(K[j]+I('1.6'))/(K[k]+I('1.6'))
    V=sum(ca)
    assert 6*V<I('.004833') and all(u<V*I('.118')*I('.118') for u in ca)
    assert all(0<v<I('.215') for v in W.values()) and W[k0,k0,k0]<I('.008755')
    assert I('.168')<L<I('.16801') and 0<z<I('.03138') and 0<off<I('.0063')
    assert I('-.000768')<D[k0]<0 and all(I('-.00436')<y<0 for y in D.values())
    print('ordered triples, uncombined ordered data',len(ordered),len(edges))
    print('L,z,D0,offset,zero cubic',*map(float,[L,z,D[k0],off,W[k0,k0,k0]]))
    print('V_nonzero, max flattening',float(6*V),float(max(ca,key=float)/V)**.5)
    return W,D,L,z,q
def bridge(W,D,L,z,q):
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/weakdual'))
    import lensweak
    i,j,k,c,l,v,d,u=lensweak.tables()
    counts=Counter(tuple(sorted(y)) for y in tri)
    assert len(c)==len(counts)
    errs=[]
    for x,y in [(l[15],L),(v[15],z),*((d[m,15],D[t]) for m,t in enumerate(names)),*((u[m],q[t]) for m,t in enumerate(names))]:
        errs.append(max(abs(F(x)-F(b,S)) for b in (y.a,y.b)))
    for a,b,g,row in zip(i,j,k,c):
        y=W[key(names[a],names[b],names[g])]*counts[a,b,g]
        errs.append(max(abs(F(row[15])-F(u,S)) for u in (y.a,y.b)))
    print('lensweak scalar and symmetric table max discrepancy',float(max(errs)))
    assert max(errs)<F('1.5e-15')
    off=-sum(D[j]/q[j] for j in names)
    eoff=max(abs(F(-sum(d[:,15]/u))-F(y,S)) for y in (off.a,off.b))
    assert eoff<F('3e-14')
    assert all((a,b,g)==(h,61,122-h) for h,(a,b,g) in enumerate((x,y,z) for x,y,z in zip(i,j,k) if y==61 and x<61))
    cubic=[(a,b,g) for a,b,g in zip(i,j,k) if 61 not in (a,b,g)]
    assert len(cubic)==1116
    assert all(((122-g,122-b,122-a) in cubic and (122-g,122-b,122-a)!=(a,b,g)) for a,b,g in cubic)
    print('conjugate pairs, offset discrepancy',len(cubic)//2,float(eoff))
if __name__=='__main__':
    assert __debug__
    for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
    bridge(*rec())
