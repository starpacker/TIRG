"""Exact tests of the midpoint identity and conditional matrix inequality."""
from fractions import Fraction as F
from itertools import product
from math import prod
import numpy as np
def check(W):
    w=np.array(W,dtype=object)
    tot=w.sum(1)
    P=np.array([[F(a,b) for a in row] for row,b in zip(w,tot)])
    pi=np.array([F(a,tot.sum()) for a in tot])
    n=len(pi)
    assert np.array_equal(w,w.T)
    assert np.array_equal(pi@P,pi)
    v=np.arange(n*3,dtype=object).reshape(-1,3)
    v=(v+3*v*v)%7-3
    v[:,1]=v[:,1]**2+v[:,2]
    A=v[:,None,:]**2*v[None,:,:]
    A=A-A.transpose(1,0,2)
    G=np.stack([sum(P[i,j]*np.outer(A[i,j],A[i,j]) for j in range(n)) for i in range(n)])
    g=sum(pi[i]*(G[i]*G[i]).sum() for i in range(n))
    vec={}
    lam=np.array([1,3,-4],dtype=object)
    for k in (1,2,4):
        one=F(0)
        initial=np.full(n,F(0),object)
        total=F(0)
        mask=np.full((n,n),F(0),object)
        for p in product(range(n),repeat=k+1):
            adj=list(zip(p,p[1:]))
            a=prod(P[i,j] for i,j in adj)
            s=sum(A[i,j] for i,j in adj)
            one+=pi[p[0]]*a*(s@s)**2
            if k==2:
                initial[p[0]]+=a*(lam@s)**2
                mask[p[0],p[1]]+=P[p[1],p[2]]*(lam@s)**2
                total+=pi[p[0]]*a*(lam@s)**4
        vec[k]=one
        if k==2:
            assert 2*sum(pi[i]*P[i,j]*mask[i,j]**2 for i,j in product(range(n),repeat=2))==total
            assert 2*sum(pi[i]*initial[i]**2 for i in range(n))<=total
    assert vec[2]<=4*(vec[1]+g)
    lhs=vec[4]-3*vec[2]
    assert lhs<0 or lhs**2<=8*vec[2]**2
    print('states, Etr G^2, E norms to fourth, dyadic ratio',n,*map(float,(g,*vec.values(),vec[4]/vec[2])))
if __name__=='__main__':
    check([[0,1,3],[1,2,5],[3,5,1]])
    check([[1,6,3,2],[6,1,1,8],[3,1,4,1],[2,8,1,3]])
    check([[0,2,2,5,7],[2,0,0,1,0],[2,0,0,4,1],[5,1,4,0,0],[7,0,1,0,1]])
