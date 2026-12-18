"""Exact finite-state tests, orbit combinatorics and an independent Wick diagnostic."""
from itertools import product,permutations
from fractions import Fraction as F
from math import prod
import numpy as np
import cubic as C
def chain():
    # Nonuniform reversible chain, one negative eigenvalue, vector-valued edges.
    w=np.array([[1,6,3,2],[6,1,1,8],[3,1,4,1],[2,8,1,3]],dtype=object)
    deg=w.sum(axis=1)
    pi=np.array([F(v,sum(deg)) for v in deg])
    P=np.array([[F(x,d) for x in row] for row,d in zip(w,deg)])
    assert np.array_equal(pi@P,pi)
    assert np.min(np.linalg.eigvals(P.astype(float)).real)<0
    v=np.array([[2,1,-1],[3,-1,1],[0,3,2],[-1,-2,5]],dtype=object)
    A=v[:,None,:]**2*v[None,:,:]
    A=A-A.transpose(1,0,2)
    E=np.linalg.matrix_power(P,4)
    b=(E[:,:,None]*A).sum(1)
    a2=a4=F(0)
    for k in (1,2,4):
        b2=b4=F(0)
        for path in product(range(4),repeat=k+1):
            steps=list(zip(path,path[1:]))
            p=pi[path[0]]*prod(E[i,j] for i,j in steps)
            s=sum(A[i,j] for i,j in steps)
            b2+=p*(s@s)
            b4+=p*(s@s)**2
        if k>1:
            assert b2<=2*a2 and b4<=8*a4
        a2,a4=b2,b4
        print('dyadic',k,float(b2),float(b4))
    for d in range(1,4):
        Q=np.linalg.matrix_power(E,d-1)
        x=sum(pi[i]*E[i,j]*Q[j,k]*E[k,l]*(A[i,j]@A[k,l]) for i,j,k,l in product(range(4),repeat=4))
        y=sum(pi[i]*Q[i,j]*(b[i]@b[j]) for i,j in product(range(4),repeat=2))
        assert x==-y<=0
        print('lag, covariance',d,float(x))

def orbit():
    def neg(v):return tuple(-x for x in v)
    tri=set()
    for perm in permutations(range(3)):
        for s in product((1,-1),repeat=3):
            t=tuple(tuple(x[i]*d for i,d in zip(perm,s)) for x in ((1,0,0),(1,1,0),(-2,-1,0)))
            tri.add(tuple(min(v,neg(v)) for v in t))
    assert len(tri)==12
    counts=[]
    for a in tri:
        overlaps=[tuple(i for i in range(3) if a[i]==b[i]) for b in tri]
        assert overlaps.count(())==7
        assert overlaps.count((0,1,2))==1
        assert [overlaps.count((i,)) for i in range(3)]==[3,1,0]
    print('12 triangles, each with 7 disjoint, 3 / 1 / 0 shared, 1 identical')

def wick():
    # Sum the crossing and adjacent diagrams separately, with float arrays.
    vec=np.array(list(C.K))
    idx=np.arange(123)
    D=np.array([1/C.K[tuple(v)] for v in vec])
    for i,k in enumerate(C.I):
        off=vec[:,None,:]-vec[None,:,:]
        def q(v):return (v**2).sum(-1)
        def mult(y):return np.where(q(y)<=9,abs(y@k)/q(np.array(k))/(1+9*q(y)),0.)
        W=(mult(k+off)+mult(k-off))/2
        adj=sum(D**2*(W@D)**2)
        i1=vec[:,None,None,:]
        y=vec[None,:,None,:]+vec[None,None,:,:]-i1
        dy=np.where(q(y)<=9,1/(1+9*q(y)),0.)
        cross=np.einsum('ijk,ij,ik,i,j,k',dy,W,W,D,D,D)
        assert cross<adj
        print('Wick cross and adjacent',i,cross,adj)
def waves():
    k=np.array(list(C.K))
    for a in C.I:
        dot=k@a
        w=abs(dot)/sum(t*t for t in a)/(1+9*(k*k).sum(1))
        assert np.all(w<=.1+1e-15)
if __name__=='__main__':
    chain()
    orbit()
    wick()
    waves()
