"""Outer bounds (6)-(8) for the exponential two-column trial paths.
Input is the 4-by-4 equal-time Gram of [f_b,f_c,Lf_b,Lf_c].
Floating-point implementation for checking. A rigorous certificate requires
outward enclosure of the input and matrix operations.
"""
import numpy as np

def delta(a):
    return a[0,1]-a[1,0]

def psi(a,b):
    # Trace norm of A^(1/2) J B^(1/2), with PSD checks.
    def root(m):
        d,v=np.linalg.eigh((m+m.T)/2)
        assert min(d) > -2e-10*max(1,np.linalg.norm(m))
        return (v*np.sqrt(np.maximum(d,0)))@v.T
    return np.linalg.norm(root(a)@np.array([[0.,1.],[-1.,0.]])@root(b),ord='nuc')

def exponential_data(gram, a, lam, h=.004):
    """Compute Hlo, Hhi, Delta, M for f as Ritz basis; no dynamics used."""
    a=np.asarray(a,dtype=float)
    gram=np.asarray(gram,dtype=float)
    assert gram.shape==(4,4) and a.shape==(2,) and min(a)>0 and lam>0 and h>0
    cov=gram[:2,:2]
    metric=lam*cov-(gram[:2,2:]+gram[2:,:2])/2
    rates=a+lam
    Ts=h*np.arange(1,5)
    # coefficients of f,Lf; exponential factors at the left endpoint,
    # slopes, right endpoints of the support
    cols=[]
    for T in Ts:
        for i,r in enumerate(rates):
            u=np.zeros(4);u[i]=-a[i]-2*lam;u[i+2]=1.
            cols.append((u,-r*T,r,T))
    for i,r in enumerate(rates):
        u=np.zeros(4);u[i]=a[i];u[i+2]=1.
        cols.append((u,0.,-r,Ts[-1]))
    def integ(matrix):
        z=np.zeros((10,10))
        for i,(u,li,ri,ti) in enumerate(cols):
            for j,(v,lj,rj,tj) in enumerate(cols):
                shift=li+lj
                end=min(ti,tj)
                rate=ri+rj
                # Stable even for nearly coinciding exponents.
                integral=end if rate==0 else -np.expm1(-abs(rate)*end)/abs(rate)
                integral*=np.exp(shift+max(rate,0)*end)
                z[i,j]=(u@matrix@v)*integral
        return (z+z.T)/2
    Hlo=integ(gram[:,:2]@np.linalg.solve(metric,gram[:2,:]))
    Hhi=integ(gram/lam)
    def U(i,t): return np.diag(np.exp(-rates*(Ts[i]-t)))
    def prod(i,j,t):return U(i,t)@cov@U(j,t)
    D=np.block([[2*(prod(i,j,0.)-prod(i,j,min(Ts[i],Ts[j]))) for j in range(4)] for i in range(4)])
    M=np.array([delta(cov@np.diag(np.exp(-T*a))) for T in Ts])
    return Hlo,Hhi,D,M

def combination_interval(Hlo,Hhi,D,M,lam,coefficients,h=.004):
    """Bounds for sum_n coefficients[n-1]*F(nh), n=1,...,4."""
    c=np.asarray(coefficients)*np.exp(lam*h*np.arange(1,5))
    T=np.kron(c.reshape((1,4)),np.eye(2))
    Hmid=(Hhi+Hlo)/2
    spread=Hhi-Hlo
    center=coefficients@M-.5*delta(T@Hmid[:8,8:])
    radius=.25*psi(T@spread[:8,:8]@T.T,spread[8:,8:])
    radius+=.5*psi(T@(Hhi[:8,:8]+D)@T.T,Hhi[8:,8:])
    return center-radius,center+radius
