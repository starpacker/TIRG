"""Independent finite-algebra checks. No draws of fields, proposals or paths."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import log1p
import numpy as np

def harmonic():
    gap=F(0)
    count=0
    for i,j in product(range(1,24),repeat=2):
        p,q=F(i,23),F(j,23)
        a=1/p-1
        b=1/q-1
        mean=2*p*q/(p+q)
        loss=(a+b)/(2+a+b)
        assert mean==1-loss
        charge=sum(v*v/(1+v)/(2+v) for v in (a,b))
        assert loss**2<=charge
        assert float(charge)<=sum(float(1-s)*log1p(float(1/s-1)) for s in (p,q))/2+1e-15
        for u in [F(0),F(-19,7),F(1,4),(q-p)/(p+q)]:
            raw=(p*(1+u)**2+q*(u-1)**2)/2
            assert raw-mean==(p+q)*(u+(p-q)/(p+q))**2/2
            gap=max(gap,raw-mean)
            count+=1
    print('harmonic comparisons, maximum slack',count,float(gap))

def triangles():
    def label(k):
        n=tuple(-v for v in k)
        return min(k,n)
    waves=list(product(range(-2,3),repeat=3))
    def shell(i):
        return [k for k in waves if sum(t*t for t in k)==i]
    rows=[]
    for a,b in product(shell(1),shell(2)):
        c=tuple(-x-y for x,y in zip(a,b))
        if c in shell(5) and c==label(c):rows.append((label(a),label(b),label(c)))
    assert len(rows)==12
    for a in rows:
        assert max(sum(x==y for x,y in zip(a,b)) for b in rows if b!=a)==1
        assert [sum(a[j]==b[j] for b in rows if b!=a) for j in range(3)]==[3,1,0]
    labels=sorted(set(sum(rows,())))
    assert len(labels)==21
    A=np.zeros((12,42))
    for i,row in enumerate(rows):
        for j,key in enumerate(row):
            k=2*labels.index(key)
            A[i,k:k+2]=np.cos([i+3*j+1,5*i+2*j+7])
    H=A@A.T/12
    t=np.array([np.mean(np.sum(np.cos(np.array([[i+3*j+1,5*i+2*j+7] for i in range(12)]))**2,1)**2)**.5 for j in range(3)])
    price=(sum(t)**2+3*t[0]**2+t[1]**2)/12
    assert np.trace(H@H)<=price
    B=A.T@A/12
    total=sum(B[i,i]*B[j,j]*(1+2*(i==j))+2*(i!=j)*B[i,j]**2 for i,j in product(range(42),repeat=2))
    assert abs(total-(np.trace(H)**2+2*np.trace(H@H)))<1e-12
    print('triangles, labels, covariance HS^2, price, Wick fourth',len(rows),len(labels),np.trace(H@H),price,total)

def edges():
    # Deterministic transfer-matrix differentiation of a generic reversible chain.
    p=np.array([[.2,.3,.5],[.1,.3,.6],[.1,.36,.54]])
    w=np.array([1,3,5])/9
    assert np.max(abs(p.T*w-w[:,None]*p))<1e-14
    a=np.array([[0.,2,-1],[-2,0,.3],[1,-.3,0]])
    b=(p*a).sum(1)
    m=w@((p*a*a).sum(1))
    c=[(w*b)@np.linalg.matrix_power(p,i)@b for i in range(3)]
    t0=w;t1=t2=np.zeros_like(w)
    for i in range(4):
        t0,t1,t2=t0@p,t1@p+t0@(p*a),t2@p+2*t1@(p*a)+t0@(p*a*a)
    exact=t2.sum()/16
    chain=m/4-sum(v*r for v,r in zip(c,[3,2,1]))/8
    lower=m/4-.75*c[0]
    assert abs(exact-chain)<1e-12 and lower<=exact
    print('tilted transfer, cross-edge identity, lower',exact,chain,lower)

def archived():
    path=Path(__file__).resolve().parents[2]/'weighted/mean.npz'
    with np.load(path) as z:
        assert np.array_equal(z['j'],np.arange(32))
        assert (z['mn']<=z['avg']).all() and (z['avg']<=z['mx']).all()
        assert (z['avg']**2<=z['ms']).all()
        # Compare the original log level with the empirical moment recalculation.
        avg=z['avg'].mean()
        ms=z['ms'].mean()
        x=sum(map(int,z['total']))/2**62
        repro=-.8*avg-.8**2*ms/2
        b=.8*np.max(np.maximum(-z['mn'],z['mx']))
        loss=.8**2*ms*b/(3*(1-b))+.8*5e-9/(1-b)+1e-11
        assert abs(x-repro)<loss
        print('mean old fixed log, quadratic comparison, difference budget',x,repro,loss)

if __name__=='__main__':
    harmonic()
    triangles()
    edges()
    archived()
