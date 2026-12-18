"""Independent time-spectrum certificate by tangent inverses and chord deficits."""
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from fractions import Fraction as F
from math import ceil
from mpmath import iv
from mpmath.libmp import to_rational
from functools import lru_cache
import numpy as np
import sys
here=Path(__file__).resolve().parent
base=here.parent/'a_lower'
layer=base/'layer'
iv.dps=48
R=iv.mpf
L=1<<68
C=1<<92
def upper(x):return F(*to_rational(x._mpi_[1]))
def eye(n):return np.eye(n,dtype=object)
def dyadic(x,f):
    return np.array([[int(float(t)*f) for t in row] for row in x],dtype=object)
def pd(a):
    # No rounding in the acceptance test. A singular test congruence cannot pass.
    assert np.array_equal(a,a.T)
    try:
        x=np.asarray(a,dtype=float)
        x=x/np.max(abs(x))
        ch=np.linalg.inv(np.linalg.cholesky(x))
    except np.linalg.LinAlgError:return False
    v=dyadic(ch/np.max(abs(ch)),2**43)
    b=v@a@v.T
    return all(2*d>r for d,r in zip(np.diag(b),np.abs(b).sum(1)))
def approximate(a):
    H=np.linalg.inv(np.asarray(a,dtype=float)/float(C))
    return dyadic((H+H.T)/2,C)
def upper_inverse(a):
    # a/C positive. Largest eigenvalue of I-AG is bounded by its maximum row sum.
    assert pd(a)
    g=approximate(a)
    gap=max(np.abs(a@g-C*C*eye(len(g))).sum(axis=1))
    assert 1000*gap<C*C
    return -((-g*C*C)//(C*C-gap))+len(g)*eye(len(g))
def lower_inverse(a):
    # If A<=a then A^-1 >= 2H-H a H for any real symmetric H.
    H=approximate(a)
    J=2*H-(H@a@H+C*C-1)//(C*C)-len(a)*eye(len(a))
    assert pd(J)
    return J
@lru_cache(None)
def backward(q):
    with np.load(here.parents[1]/'goal03r3/adjoint/beta.npz') as f:
        pi,vec=[list(map(lambda x:F(float(x)),f[k][q][::-1])) for k in ('beta','b')]
    assert vec[0]==0 and pi[0]>=0
    pi=pi[1:];vec=vec[1:]
    assert all(x>0 for x in pi)
    v=[x/y for x,y in zip(vec,pi)]
    d=1-sum(x*y for x,y in zip(v,vec))
    assert d>0
    return np.array([[ceil(C*((1/pi[i] if i==j else 0)+v[i]*v[j]/d)) for j in range(63)] for i in range(63)],object)+63*eye(63)
def params(K):
    with np.load(layer/f'proposal_{K}.npz') as f:
        W=[dyadic(w,L) for w in f['W']]
        k=[[F(ceil(float(x)*1e6),10**6) for x in v] for v in f['k']]
        m=[ceil(float(y)) for y in f['m']]
    p=[sum(col) for col in zip(*k)]
    s=[x/8+y for x,y in zip(k[1],k[2])]
    assert all(y>=z>0 for y,z in zip(p,s)) and min(m)>0
    return W,p,s,m
def pencil(K,q):
    W,p,s,m=params(K)
    n=63
    t=R(K)/3200
    plus,minus=iv.exp(t),iv.exp(-t)
    e=ceil(C*upper((plus+minus)/2-1))
    o=ceil(C*upper((plus-minus)/2))
    U=upper_inverse(W[q]*(C//L))
    assert pd(W[1-q])
    H=(backward(q)+m[q]-1)//m[q]+n*eye(n)
    H[:62,:62]+=(e*W[q]+o*W[1-q]+L-1)//L+62*eye(62)
    J=lower_inverse(H)
    A=J-np.diag([ceil(C/y) for y in [p[q]]*48+[s[q]]*15]).astype(object)
    A[1:,1:]-=U
    B=np.zeros_like(J)
    B[1:,:]-=J[:-1,:];B[:,1:]-=J[:,:-1]
    D=np.zeros_like(J)
    D[1:,1:]=J[:-1,:-1]+U
    return A,B,D
def cover(K,q):
    A,B,D=pencil(K,q)
    n=0
    cells=[]
    def chord(a,b,d):
        nonlocal n
        assert d<=2**18
        def ok(t):
            nonlocal n
            n+=1
            return pd((4*d*d)*A+(4*d*t)*B+(4*t*t-(b-a)**2)*D)
        if ok(a) and ok(b):cells.append(d)
        else:
            chord(2*a,a+b,2*d)
            chord(a+b,2*b,2*d)
    chord(-1,1,1)
    assert sum(F(1,d) for d in cells)==1
    print('tangent and chord certificate K,parity,cells,max denominator,checks',K,q,len(cells),max(cells),n,flush=True)
if __name__=='__main__':
    assert __debug__
    for k in list(map(int,sys.argv[1:])) or [50,47,53,57]:
        for q in (0,1):cover(k,q)
