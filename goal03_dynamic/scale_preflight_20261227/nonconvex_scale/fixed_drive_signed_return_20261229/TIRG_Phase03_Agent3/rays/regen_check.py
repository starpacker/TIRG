"""Finite-state validation of regeneration identities, not a physical M1 simulation."""
import numpy as np
from itertools import product
rho=.11
m=6
states=list(product(range(3),[-1,1]))
inv=np.array([states.index((i,-s)) for i,s in states])
nu=np.ones(6)/6
ix=np.arange(6)//2
def kernel(j,l):
    K=np.zeros((6,6))
    for a,(x,z) in enumerate(states):
        for b,(y,v) in enumerate(states):
            p=(.5+.5*v*(.22*z+.78*(l+j)))
            K[a,b]=p*(1/3+j*z*([0,1,-1][(y-x)%3]))
    assert np.max(abs(K.sum(1)-1))<1e-13 and np.min(K)>2*rho/6
    return K
def split(j,l):
    K=kernel(j,l)
    assert np.max(abs(K-kernel(-j,-l)[inv,:][:,inv]))<1e-13
    Q=(K-rho*nu)/(1-rho)
    pi=np.linalg.solve(np.eye(6)-(1-rho)*Q.T,rho*nu)
    assert np.max(abs(pi@K-pi))<1e-13
    if j==0: assert np.max(abs(pi[:,None]*K-(pi[:,None]*K).T))<1e-13
    return K,Q,pi
def movie(A,pi,k):
    F=pi[None,:]
    for t in range(k):
        if t:F=F@A
        F=(F[:,None,:]*(ix[None,None,:]==np.arange(3)[None,:,None])).reshape(-1,6)
    return F.sum(1)
def dist(a,b):return np.linalg.norm(np.sqrt(a)-np.sqrt(b))**2
def test(g):
    K,Q,pi=split(g,g)
    L,R,r=split(0,g)
    _,Qm,pim=split(-g,-g)
    p=movie(K,pi,m);q=movie(L,r,m)
    cache={}
    for first in [0,1]:
        for n in range(1,m+1):
            v=movie(Q,pi if first else nu,n);w=movie(R,r if first else nu,n)
            assert np.max(abs(v-movie(Qm,pim if first else nu,n)))<1e-12
            cache[first,n]=v,w,dist(v,w)
    pp=0;qq=0;upper=0;mix=0
    for flags in product((0,1),repeat=m-1):
        pts=[0]+[i+1 for i,b in enumerate(flags) if b]+[m]
        a=b=np.array([1.])
        cost=0
        for i,j in zip(pts,pts[1:]):
            v,w,h=cache[int(i==0),j-i]
            a=np.kron(a,v);b=np.kron(b,w);cost+=h
        wt=rho**sum(flags)*(1-rho)**(m-1-sum(flags))
        pp+=wt*a;qq+=wt*b;upper+=wt*cost;mix+=wt*dist(a,b)
    assert np.max(abs(pp-p))+np.max(abs(qq-q))<1e-12
    assert dist(p,q)<=mix+1e-14 and mix<=upper+1e-14
    hb=2*(1-np.sqrt(pi*r)@np.linalg.matrix_power(np.sqrt(K*L),m-1)@np.ones(6))
    print("g",g,"A",dist(p,q),"split",mix,"upper",upper,"B",hb)
    return np.array([dist(p,q),hb])
x=test(.02); y=test(.01); z=test(.005)
assert np.allclose(y/z,[16,4],rtol=.01)
print("regeneration, parity, Hellinger tensor bound and small-source powers PASS")
