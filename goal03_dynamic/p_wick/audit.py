"""Diagnostic cross-check by shifted Gaussian polynomials.
Only deterministic probes. Binary64 checks do not enter the bound.
"""
import sys,json
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'goal03r15'))
import mixed as m
from check import run,representatives,S,XYZ
assert np.array_equal(XYZ,m.u)
n=m.n
Q=m.q
K=m.k
M=1+.4*K
e0=float(m.mx.e0)
e1=float(m.mx.e1)
_,der,contract,rate=m.cubic(m.L[3])
arr=np.arange(n)
ix={tuple(v):i for i,v in enumerate(m.u)}

def tensor(p):
    t=[m.mx.p3,m.mx.p4][p-1]
    k=K[t];q=Q[t]
    Y=.01*(k.sum(1)[:,None]-2*k)-float(m.b)/2 if p==1 else np.full_like(q,-1/6)
    c=-(p+1)*(q*Y).sum(1)/(2*((M[t]*q).sum(1)+q.sum(1)**2-(q*q).sum(1)))
    return (122-t[:,0],*t[:,1:].T,c)
r,c,d,a=tensor(1)
A=np.zeros((n,n,n))
A[d,r,c]=a
r,c,x,y,a=tensor(2)
bias=np.diag(np.bincount(r,2*a*a/(Q[x]*Q[y]),minlength=n))
def noise(z):
    L=np.einsum('uij,u->ij',A,z)
    D=np.array(A,dtype=complex)
    np.add.at(D,(x,r,c),2*a*z[y])
    quad=np.zeros((n,n),complex)
    np.add.at(quad,(r,c),a*z[x]*z[y])
    base=-np.diag(e1/(2*(M+Q)))
    N=base+L+quad
    R1=-2*M*((base+L/2+quad/3)@z)
    R1[61]+=e0
    # Expected N^2 via ordinary matrix multiplication and derivatives.
    H=N@N+bias
    H+=D.transpose(1,0,2).reshape(n,-1)@(D[::-1]/Q[:,None,None]).reshape(-1,n)
    return N,D,H,R1

# Use the original cubic-orbit routine for G'. Compute only requested (i,j).
gprime=np.array([der(z)/rate for z in np.eye(n)])
gaps={}
for out in representatives:
    for d,j in np.argwhere(gprime[:,out,:]!=0):
        sel=(x==122-d)
        gaps[out,d,j]=(y[sel],r[sel],c[sel],2*a[sel])
def shifted(z):
    N,D,H,R1=noise(z)
    l=Q*z
    R=R1+H@l
    # Gaussian shift of R0: Wick monomials become ordinary powers.
    Z=m.mult(z)
    Z2=m.spec(m.physical(z)**2)[m.D]
    J=e1*np.eye(n)-.5*Z2+(m.grad-float(m.b))*Z
    R0=(e1*np.eye(n)-Z2/6+(m.grad-float(m.b))*Z/2)@z
    R0[61]+=e0
    G=der(z)/rate
    F=G@z/2
    p=G@(R0-R)+contract(2*N+H)/rate+J.conj().T@F
    # G(R0-R): one cross contraction. Evaluate the derivative of the
    # ordinary shifted product H(z) @ (Q z), before algebraic cancellation.
    Du=D[::-1]@l
    for (o,d,j),(u,row,col,h) in gaps.items():
        k=122-d
        A=D[k,j]@(N@l)+N[j]@(D[k]@l)
        ii=row==j
        A+=np.sum(h[ii]*Du[u[ii],col[ii]]/Q[u[ii]])
        A+=np.sum(h*D[122-u,j,row]*l[col]/Q[u])
        p[o]+=gprime[d,o,j]*(J[j,k]+2*M[j]*N[j,k]-A-Q[k]*H[j,k])/Q[d]
    # R0'^T F: all one- and two-pair contractions.
    G1=der(np.ones(n))/rate
    for k,d in np.argwhere(G1):
        e=ix[tuple(m.u[k]-m.u[d])]
        p[61]-=G1[k,d]/(2*Q[d]*Q[e])
        for i in representatives:
            j=ix.get(tuple(m.u[i]-m.u[k]+m.u[d]))
            if j is None:continue
            p[i]+=G[k,d]*((m.grad[k,i]-float(m.b) if j==61 else 0)-z[j])/Q[d]
    return R+p/.00165

def verify():
    y=m.pack(np.sin(.33+np.arange(n)*1.73)+.2*np.cos(.71*np.arange(n)))/(2*np.sqrt(Q))
    # An all-positive and a non-even complex Fourier argument, not samples.
    args=[.61/np.sqrt(Q),y]
    ts=np.arange(-3,4)*.5
    exact=[np.linalg.solve(np.vander(ts,7,increasing=True),
                           np.stack([shifted(t*a) for t in ts])) for a in args]
    errors=np.zeros((2,5))
    def probe(i,n,w,t):
        for j,z in enumerate(args):
            core=np.prod(z[w],axis=0)
            mid=np.sum(core*((t.l+t.h)/float(2*S)))
            tol=np.sum(abs(core)*((t.h-t.l)/float(2*S)))
            error=abs(mid-exact[j][n,i])
            assert error<=tol+1e-11,(i,n,j,mid,exact[j][n,i],tol)
            errors[j,n]=max(errors[j,n],float(error))
    quote=run(probe)
    assert quote==json.loads((here/'checked.json').read_bytes())
    print('Verified exact receipt and both shifted polynomial probes.')
    print('Maximum midpoint discrepancies within directed enclosures + 1e-11')
    print(errors)
if __name__=='__main__':verify()
