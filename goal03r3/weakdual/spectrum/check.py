"""Full-spectrum PSD certificate using Python integers and the unchanged beta table."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
import numpy as np
here=Path(__file__).resolve().parent
n=63
scale=1<<68
ks=[F('.812'),F('.569')]
ms=[319000,709000]
def identity(d):
    return np.eye(d,dtype=object)
def quant(M):
    # Exact dyadic scale, including the choice of any floating input.
    M=np.asarray(M,float)
    return np.array([[int(float(x)*scale) for x in v] for v in M],object)
def floor(M,d):
    assert np.array_equal(M,M.T)
    return M//d-len(M)*identity(len(M))
def psd(M):
    # Every leading pivot must be strictly positive. The Schur complement
    # is rounded toward the negative cone, even in the presence of mixed signs.
    assert np.array_equal(M,M.T) and M.dtype==object
    while len(M):
        p=M[0,0]
        if p<=0:return False
        v=M[1:,0]
        M=M[1:,1:]-np.outer(v,v)//p
        ix=np.diag_indices_from(M)
        M[ix]-=len(M)
    return True
def coefficients():
    # Upper rational squares for the conditional parity norms.
    x=F(9,320)
    a=F(1);c=s=F(0)
    for i in range(1,18):
        a*=x/i
        if i%2:s+=a
        else:c+=a
    tail=2*a*x/18
    return ceil(scale*(c+tail)),ceil(scale*(s+tail))
def inputs(path=None):
    with np.load(here.parents[1]/'adjoint/beta.npz') as ar:
        beta=ar['beta']
        b=ar['b']
        assert beta.shape==b.shape==(2,n+1)
        assert np.all(beta[:,63]>=0) and np.all(b[:,63]==0)
        B=[]
        for q in range(2):
            v=[F(float(y)) for y in b[q,62::-1]]
            p=[F(float(y)) for y in beta[q,62::-1]]
            M=np.diag(p)-np.outer(v,v)
            assert all(x>0 for x in p) and sum(x*x/y for x,y in zip(v,p))<1
            a=np.array([[int((z*scale).__floor__()) for z in row] for row in M],object)
            B.append(a-n*identity(n))
    if path is None:path=here/'candidate3.npz'
    with np.load(path) as ar:
        W=[quant(t) for t in ar['W']]
    for m in W:
        assert m.shape==(n-1,n-1) and psd(m)
    return B,W
def witness(B,W,q,k,m):
    C,S=coefficients()
    A=np.zeros((n,n),object)
    A[:-1,:-1]=C*W[q]+S*W[1-q]
    tofloat=lambda a:np.asarray(a,float)/float(scale)
    inv=lambda a:np.linalg.inv(tofloat(a))
    g=tofloat(A)/float(scale)+inv(B[q])/m
    J=quant((1-1e-7)*np.linalg.inv((g+g.T)/2.))
    J=np.tril(J)+np.tril(J,-1).T
    U=quant((1+1e-7)*inv(W[q]))
    U=np.tril(U)+np.tril(U,-1).T
    top=J+floor(-(J@A@J),scale**3)
    assert psd(np.block([[top,J],[J,m*B[q]]])),('J',q)
    I=identity(n-1)*scale
    assert psd(np.block([[U,I],[I,W[q]]])),('inv',q)
    a=J-identity(n)*ceil(scale/k)
    a[1:,1:]-=U
    d=np.zeros_like(J)
    d[1:,:]-=J[:-1,:]
    b=d+d.T
    c=np.zeros_like(J)
    c[1:,1:]=J[:-1,:-1]+U
    return a,b,c
def certify(a,b,c,verbose=False):
    assert psd(a-b+c) and psd(a+b+c)
    # Bernstein coefficients on intervals [l/d, r/d].
    stack=[(-1,1,1)]
    cells={}
    while stack:
        l,r,d=stack.pop()
        assert d<=2**18,(l,r,d)
        M=(2*d*d)*a+((l+r)*d)*b+(2*l*r)*c
        if psd(M):
            cells[d]=cells.get(d,0)+1
        else:
            assert psd((4*d*d)*a+(2*d*(l+r))*b+((l+r)**2)*c),(l,r,d)
            stack.append((2*l,l+r,2*d))
            stack.append((l+r,2*r,2*d))
    assert sum(F(cnt,d) for d,cnt in cells.items())==1
    if verbose:print('dyadic widths /2, counts',sorted(cells.items()),flush=True)
    return cells
def verify(path=None,verbose=False):
    B,W=inputs(path)
    for i in range(2):
        if verbose:print('parity,k,m',i,ks[i],ms[i],flush=True)
        certify(*witness(B,W,i,ks[i],ms[i]),verbose)
    return True
def squared(forward,backward):
    # Inputs are squared RMS bounds as rational numbers, even first.
    a=[F(x) for x in forward]
    b=[F(x) for x in backward]
    assert len(a)==len(b)==2 and min(a+b)>=0
    return 64*sum(k*x for k,x in zip(ks,a))*sum(m*y for m,y in zip(ms,b))
if __name__=='__main__':
    verify(verbose=True)
    t=squared((F('.00015')**2,F('.00026')**2),(F('2e-6')**2,F('.94e-6')**2))
    print('example only, squared and RMS',t,float(t)**.5)
