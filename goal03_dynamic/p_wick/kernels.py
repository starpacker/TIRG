"""Signed Wick coefficients for the 03R.16 linear form p through order four.
Uses outward fixed-point arithmetic, no Gaussian arrays or physical histories.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import factorial,prod,comb,ceil
from functools import cache
from collections import Counter
import json,sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'goal03r16'))
import wick as W
assert __debug__ and Path(W.__file__).resolve().parent==here.parents[1]/'goal03r16'

# Signed 10^-10 grid with checked int64 products.
S=10**10
class B:
    def __init__(self,l,h):
        self.l=np.asarray(l,dtype=np.int64)
        self.h=np.asarray(h,dtype=np.int64)
        assert np.all(self.l<=self.h) and self.size()<2**60
    def size(self):
        return max(-int(self.l.min(initial=0)),int(self.h.max(initial=0)))
    def __getitem__(self,x):return B(self.l[x],self.h[x])
    def __neg__(self):return B(-self.h,-self.l)
    def __add__(self,v):
        if isinstance(v,int) and not v:return self
        return B(self.l+v.l,self.h+v.h)
    __radd__=__add__
    def __sub__(self,v):return self+(-v)
    def mul(self,num,den=1):
        num=np.asarray(num,dtype=np.int64)
        den=np.asarray(den,dtype=np.int64)
        assert num.min(initial=0)>=0 and np.all(den>0)
        assert self.size()*int(num.max(initial=0))<2**62
        return B((self.l*num)//den,-((-self.h*num)//den))
    def __mul__(self,v):
        assert self.size()*v.size()<2**62
        ll,hh=self.l*v.l,self.h*v.h
        lh,hl=self.l*v.h,self.h*v.l
        l=np.minimum(np.minimum(ll,hh),np.minimum(lh,hl))
        h=np.maximum(np.maximum(ll,hh),np.maximum(lh,hl))
        return B(l//S,-((-h)//S))
    def sum(self,axis):
        assert self.size()*self.l.shape[axis]<2**62 and self.h.shape==self.l.shape
        return B(self.l.sum(axis),self.h.sum(axis))
def boxed(a):return B(a*S//1,ceil(a*S))
XYZ=np.asarray(list(W.lattice),dtype=np.int64)
I=np.arange(123)
K=np.r_[np.array(list(W.lattice.values()),dtype=np.int64),-9999]
Q=500*K+1487
code=XYZ@np.array([961,31,1])
ids=np.full(31**3,123,dtype=np.int64)
ids[code]=I
assert np.array_equal(ids[code],I) and np.all(XYZ[::-1]==-XYZ)
Omega=W.omega
R=1/(24*W.rho*W.lam)
def orbit(x):
    return {tuple(t*s for t,s in zip(u,v)) for u in permutations(x)
            for v in product((-1,1),repeat=3)}
representatives={i:len(orbit(x)) for i,x in enumerate(XYZ) if tuple(x)==tuple(sorted(map(abs,x)))}
assert len(representatives)==10 and sum(representatives.values())==123
def tri(i,j,k):
    return ((K[i]+K[j]+K[k]==72)&(K[i]*K[j]*K[k]==9*18*45)&
            (K[i]**2+K[j]**2+K[k]**2==9**2+18**2+45**2))
trips={i:[(j,d) for j in I if (d:=ids[code[i]-code[j]])!=123 and tri(i,j,d)] for i in I}
assert sum(map(len,trips.values()))==144
e0=sum(F(int(k),50)/W.q(int(k)) for k in K[:-1])-W.b*(1+W.V/2)-W.b**3/6
e1=W.e1
shell=sorted(set(W.lattice.values()))
C=np.asarray([shell.index(k) for k in K[:-1]]+[9])
def table(d):
    x=np.zeros((10,)*d,dtype=np.int64)
    y=x.copy()
    for l in product(range(9),repeat=d):
        if d==2 and l[0]!=l[1]:continue
        a=W.a(*(shell[i] for i in l))
        x[l]=a*S//1;y[l]=ceil(a*S)
    return B(x,y)
tables=[table(i) for i in (2,3,4)]
def A(*args):return tables[len(args)-2][tuple(C[i] for i in args)]
def divq(x,i):return x.mul(500,Q[i])
def timesq(x,i):return x.mul(Q[i],500)
def L(x):return x.mul(R.numerator,R.denominator)
def qrat(i):return F(int(Q[i]),500)

@cache
def zero(i):
    # N^2 of Wick degree zero, necessarily the diagonal.
    x,y=np.indices((123,123))
    k=ids[code[i]-code[x]-code[y]]
    h=ids[code[i]-code[I]]
    a=A(i,i);b=A(i,h,I);d=A(i,k,x,y)
    return a*a+divq(b*b,I).sum(0)+divq(divq(d*d,x),y).sum(1).sum(0).mul(2)

@cache
def one(i):
    # Indexed by the right column k. Input x=i-k, invalid rows map to 0.
    k=I[:,None];u=I[None,:]
    x=ids[code[i]-code[I]]
    d=ids[code[i]-code[u]]
    f=ids[code[k]-code[u]]
    z=A(i,d,u)*A(d,k,u,x[:,None])+A(i,f,u,x[:,None])*A(f,k,u)
    return (A(i,i)+A(I,I))*A(i,I,x)+divq(z,u).sum(1).mul(2)

@cache
def two(i):
    # Indexed by the two external (ordered) legs x,y.
    x=I[:,None];y=I[None,:]
    k=ids[code[i]-code[x]-code[y]]
    a=ids[code[i]-code[x]]
    ans=(A(i,i)+A(k,k))*A(i,k,x,y)+A(i,a,x)*A(a,k,y)
    # For the paired case the inner leg is i-x-u; it need not equal a.
    for h in range(0,len(I),12):
        u=I[h:h+12,None,None]
        d=ids[code[i]-code[x]-code[u]]
        val=A(i,d,x,u)*A(d,k,y,u)
        ans=ans+divq(val,u).sum(0).mul(4)
    return ans
def three(i,k,x,y,z):
    a=ids[code[i]-code[x]]
    t=ids[code[k]+code[z]]
    return A(i,a,x)*A(a,k,y,z)+A(i,t,x,y)*A(t,k,z)
def four(i,k,x,y,z,t):
    a=ids[code[i]-code[x]-code[y]]
    return A(i,a,x,y)*A(a,k,z,t)

def meter(i):return 5+2*K[i]
def force(i,x,y):
    return B((K[x]+K[y]-K[i])*(S//100)-412*(S//1000),
             (K[x]+K[y]-K[i])*(S//100)-412*(S//1000))
def small(i,word):
    n=len(word)
    if n==0:
        assert K[i]==0
        return boxed(e0-R*sum(1/(2*qrat(j)*qrat(d)) for k in I for j,d in trips[k]))
    if n==1:
        assert word[0][0]==i
        s=-A(i,i).mul(2*meter(i),5)+timesq(zero(i),i)
        u=boxed(F())
        for j,d in trips[i]:
            # contraction of G with R0-R1; G' : 2N; contraction of R0' with F.
            v=force(j,d,i).mul(2)+A(j,d,i).mul(2*meter(j),5)
            u=u+divq(v,d)+A(j,d,i).mul(2)+divq(force(j,d,i).mul(2),d)
            u=u-timesq(divq(one(j)[i],d),i)
        return s+L(u)
    if n==2:
        x,t=word
        s=-A(i,x,t).mul(meter(i),5)+timesq(one(i)[t],t)
        u=boxed(e1).mul(tri(i,x,t).astype(np.int64),2)
        # Ordinary product R0'^T F, exactly one contraction.
        inv=np.array([ceil(S*sum(1/qrat(d) for j,d in trips[k])) for k in I],dtype=np.int64)
        u=u-B(inv[t]-1,inv[t])
        for j,d in trips[i]:
            v=boxed(F(-1,2))+A(j,x,t,d).mul(2*meter(j),5)
            u=u+divq(v,d)+A(j,d,x,t).mul(2)
            u=u+(boxed(e1)+A(j,j).mul(2*meter(j),5)-timesq(zero(j),j)).mul((x==d).astype(np.int64))
            w=two(j)[122-d,x]+two(j)[x,122-d]
            u=u-timesq(divq(w,d),t)
        return s+L(u)
    if n==3:
        x,y,t=word
        s=-A(i,x,y,t).mul(2*meter(i),15)+timesq(two(i)[x,y],t)
        b=ids[code[x]+code[y]]
        use=tri(x,y,b).astype(np.int64)
        u=force(b,t,i).mul(use)
        for j,d in trips[i]:
            v=force(j,y,t)+A(j,y,t).mul(meter(j),5)-timesq(one(j)[t],t)
            u=u+v.mul((x==d).astype(np.int64))
            w=three(j,t,122-d,x,y)+three(j,t,x,122-d,y)+three(j,t,x,y,122-d)
            u=u-timesq(divq(w,d),t)
        return s+L(u)
    assert n==4
    x,y,z,t=word
    s=timesq(three(i,t,x,y,z),t)
    b=ids[code[x]+code[y]]
    u=-boxed(F(1,4)).mul(tri(x,y,b).astype(np.int64))
    for j,d in trips[i]:
        v=boxed(F(-1,6))+A(j,y,z,t).mul(2*meter(j),15)-timesq(two(j)[y,z],t)
        u=u+v.mul((x==d).astype(np.int64))
        w=four(j,t,122-d,x,y,z)+four(j,t,x,y,122-d,z)
        u=u-timesq(divq(w,d),t).mul(2)
    return s+L(u)

def terms(i,n):
    if n==0:
        assert i==61
        return np.empty((0,1),dtype=np.int64),small(i,[])
    a=np.indices((123,)*(n-1),dtype=np.int64).reshape(n-1,-1) if n>1 else np.zeros((0,1),dtype=np.int64)
    t=ids[code[i]-code[a].sum(axis=0)]
    word=np.vstack((a,t))[:,t!=123]
    vals=small(i,word)
    if n==1:
        return word,B(np.atleast_1d(vals.l),np.atleast_1d(vals.h))
    keys=np.sort(word,axis=0).T@np.array([123**j for j in range(n)])
    keys,inv=np.unique(keys,return_inverse=True)
    sorted_word=np.array([(keys//123**j)%123 for j in range(n)])
    def collect(x):
        assert vals.size()*factorial(n)<2**62
        arr=np.zeros(len(keys),dtype=np.int64)
        np.add.at(arr,inv.ravel(),x)
        return arr
    return sorted_word,B(collect(vals.l),collect(vals.h))
if __name__=='__main__':print('Use check.py to evaluate the coefficients and their fourth-moment bound.')
