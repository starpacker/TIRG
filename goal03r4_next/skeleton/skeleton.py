"""Exact marked finite-state test of accepted-skeleton and bridge contraction."""
from itertools import product
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/fold'))
from exact import chain
def kernel(g,loss):
    K,T=chain(g)
    s=np.array([100-i%3 if loss else 100 for i in range(6)],dtype=object)
    C=s[:,None]*T
    r=s*np.diag(K-T)
    P=C+np.diag(r)
    assert min(r)>0 and np.all(P.sum(1)==s*408)
    return C,r,P
def mul(a,b):
    n=len(a)
    return [sum(a[k]*b[i-k] for k in range(i+1)) for i in range(n)]
def h(v,k):
    a=[1]+[0]*k
    for x in v:
        for j in range(1,k+1):a[j]+=x*a[j-1]
    return a[-1]
def charge(a,b):
    return F((a-b)**2,2*(a+b)) if a+b else F(0)
def check(g,loss):
    T,r,K=kernel(g,loss)
    M=np.linalg.matrix_power(K,4)
    b=np.ones(6,dtype=object)@np.linalg.matrix_power(K,48)
    rebuilt=np.zeros((6,6),dtype=object)
    groups={}
    detailed=F(0)
    for n in range(5):
        for path in product(range(6),repeat=n+1):
            x,y=path[0],path[-1]
            a=h([r[z] for z in path],4-n)
            p=a*prod(T[i,j] for i,j in zip(path,path[1:]))
            q=a*prod(T[j,i] for i,j in zip(path,path[1:]))
            rebuilt[x,y]+=p
            A,B=b[x]*p,b[y]*q
            detailed+=charge(A,B)
            key=tuple(z%3 if (i%2 and i<n) else z for i,z in enumerate(path))
            u,v=groups.get(key,(0,0));groups[key]=(u+A,v+B)
    assert np.array_equal(M,rebuilt)
    # Independent contraction with generating functions for rejection positions.
    compressed=F(0)
    for path,(a,c) in groups.items():
        n=len(path)-1
        def geom(z):return [r[z]**i for i in range(5-n)]
        def collapse(reverse):
            def edge(i,j):return T[j,i] if reverse else T[i,j]
            v=geom(path[0])
            for i in range(0,n-1,2):
                x,z,y=path[i:i+3]
                f=[0]*(5-n)
                for u in (z,z+3):
                    f=[p+edge(x,u)*edge(u,y)*q for p,q in zip(f,geom(u))]
                v=mul(mul(v,f),geom(y))
            if n%2:v=[x*edge(*path[-2:]) for x in mul(v,geom(path[-1]))]
            assert type(v[-1])==int
            return (b[path[-1]] if reverse else b[path[0]])*v[-1]
        assert collapse(False)==a and collapse(True)==c
        compressed+=charge(a,c)
    endpoints=sum(charge(b[i]*M[i,j],b[j]*M[j,i]) for i,j in product(range(6),repeat=2))
    Z=sum(b@M)
    assert 0<=endpoints<=compressed<=detailed<=Z
    if g==0 and not loss:assert detailed==0
    if g!=0:assert endpoints<compressed<detailed
    print('drive,loss,states,survival,one-block Q per surviving unit',g,loss,len(groups),
          float(F(Z,6*40800**52)),*[float(q/Z) for q in (detailed,compressed,endpoints)])
if __name__=='__main__':
    for g,l in ((0,False),(1,False),(1,True),(-1,True)):check(g,l)
