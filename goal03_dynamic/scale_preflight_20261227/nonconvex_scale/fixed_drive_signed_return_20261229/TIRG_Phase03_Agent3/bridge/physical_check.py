"""Finite-drive static response check with exact polynomial OU propagation.
All five observation factors are active. No M1 data are sampled."""
import itertools as it
from functools import lru_cache
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from numpy.polynomial.legendre import leggauss

h=.004
pows=sorted([a for a in it.product(range(6), repeat=3) if sum(a)<=5],key=sum)
idx={p:i for i,p in enumerate(pows)}
n=len(pows)
one=np.eye(n)[0]
var=np.array([np.eye(n)[idx[tuple(p)]] for p in np.eye(3,dtype=int)])
eye=np.eye(3,dtype=int)
D=np.zeros((3,n,n)); X=np.zeros_like(D)
for i in range(3):
    for j,p in enumerate(pows):
        if p[i]>0: D[i,idx[tuple(p-eye[i])],j]=p[i]
        if sum(p)<5: X[i,idx[tuple(p+eye[i])],j]=1
ij=[(i,j,idx[tuple(np.add(a,b))]) for i,a in enumerate(pows) for j,b in enumerate(pows) if sum(a)+sum(b)<=5]
ii,jj,kk=np.array(ij).T
def mul(a,b):
    return np.bincount(kk,weights=a[ii]*b[jj],minlength=n)
def drift(B):
    return sum(B[i,j]*X[j]@D[i] for i in range(3) for j in range(3))
def moments(B):
    cov=solve_continuous_lyapunov(B,-2*np.eye(3))
    assert np.linalg.eigvalsh(cov).min()>0
    @lru_cache(None)
    def m(a):
        if not any(a):return 1.
        i=next(i for i in range(3) if a[i])
        b=a-eye[i]
        return sum(b[j]*cov[i,j]*m(tuple(b-eye[j])) for j in range(3) if b[j])
    return np.array([m(a) for a in pows])

K=np.diag([17.,31.,46.])
L0=sum(d@d for d in D)+drift(-K)
tests=[one+2*var[0],one-1.3*var[1],one+.8*var[0]+var[1],one-1.2*var[0],one+1.6*var[1]]
def run(F,case):
    act=drift(F)
    Lp=L0+act; Lm=L0-act
    mp=moments(-K+F); mm=moments(-K-F)
    m=.5*(mp+mm); dm=.5*(mp-mm)
    assert np.linalg.norm(m@L0+dm@act)<1e-12
    assert np.linalg.norm(dm@L0+m@act)<1e-12
    def msgs(L,f):
        M=[f[0]]
        E=expm(h*L)
        for z in f[1:]:
            M.append(mul(z,E@M[-1]))
        return M
    A=msgs(Lm,tests)
    B=msgs(Lp,tests[::-1])[::-1]
    direct=mp@(B[0]-msgs(Lp,tests)[-1])
    W=np.zeros((3,n)); integ=np.zeros(n)
    nodes,weights=leggauss(12)
    for r,w in zip((nodes+1)*h/2,weights*h/2):
        left=expm(r*Lm); right=expm((h-r)*Lp)
        for i in range(4):
            a=left@A[i]; b=right@B[i+1]
            integ+=w*mul(a,b)
            for j in range(3):
                W[j]+=w*(mul(b,D[j]@a)-mul(a,D[j]@b))
    div=sum((D[i]-K[i,i]*X[i])@W[i] for i in range(3))
    assert np.max(np.abs(div-A[-1]+B[0]-act@integ))<2e-12
    proj=np.zeros(n)
    proj[1:]=np.linalg.solve(L0[1:,1:],div[1:])
    assert np.max(np.abs(div-L0@proj))<1e-11
    V=B[0]+A[-1]-L0@integ
    rhs=dm@(V+act@proj)
    trial=dm@V-m@div
    assert max(abs(direct-rhs),abs(trial-direct))<1e-12
    if case in ('gradient','solenoidal'): assert abs(direct)<1e-12
    else: assert abs(direct)>1e-6 and abs(dm@act@proj)>1e-7
    print(f'{case}  direct={direct:.11g}  dynamic={dm@V:.11g}  projection={dm@act@proj:.11g}  error={max(abs(direct-rhs),abs(trial-direct)):.2g}')
if __name__=='__main__':
    F=np.array([[0.,0.,13.],[0.,0.,-9.],[7.,15.,0.]])
    run(F,'mixed')
    run(F+F.T,'gradient')
    run(np.linalg.solve(K,25*(F-F.T)),'solenoidal')

