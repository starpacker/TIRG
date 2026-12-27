"""Deterministic finite-state algebra check of full-movie passive Poisson identities.
Not a TIRG physical model or sampling run.
"""
import itertools,numpy as np
from scipy.linalg import expm,expm_frechet
rng=np.random.default_rng(7721);n=6;ix=np.arange(n)[::-1];P=np.eye(n)[ix]
max1=0.;max2=0.;maxodd=0.;scale=[]
for it in range(20):
 A=rng.uniform(.8,1.2,(n,n));A=(A+A.T)/2;A=(A+P@A@P)/2;A-=np.diag(A.sum(1))
 C=rng.uniform(-1,1,(n,n));C-=np.diag(C.sum(1));C=(C-P@C@P)/2
 gamma=.2
 L=A+gamma*C
 assert np.min(L[~np.eye(n,dtype=bool)])>0
 rho=np.linalg.solve(np.vstack([L.T[:-1],np.ones(n)]),np.r_[np.zeros(n-1),1])
 mu=np.ones(n)/n
 def psi(h):
    assert abs(mu@h)<1e-10
    return np.linalg.solve(A+np.outer(np.ones(n),mu),h)
 for even in (True,False):
    obs=rng.uniform(.05,1,(3,n));obs=(obs+obs[:,ix])/2 if even else obs
    obs/=obs.sum(0)
    gaps=[.12,.18,.07]
    T0=[expm(t*A)for t in gaps];T=[expm(t*L)for t in gaps];T1=[expm_frechet(t*A,t*C,compute_expm=False)for t in gaps]
    def H(y,Ts,one=None):
        def F(yy,ts,oo):
            f=obs[yy[-1]].copy()
            for j in range(len(ts)-1,-1,-1):
                f=obs[yy[j]]*((oo[j] if oo is not None and oo[j] is not None else ts[j])@f)
            return f
        return F(y,Ts,one)-F(y[::-1],Ts[::-1],None if one is None else one[::-1])
    for y in itertools.product(range(3),repeat=4):
        h=H(y,T);h0=H(y,T0)
        ps0=psi(h0);d=rho@h
        first=rho@(h-h0-gamma*C@ps0)
        max1=max(max1,abs(d-first))
        h1=sum(H(y,T0,[T1[j]if j==k else None for j in range(3)])for k in range(3))
        if even:
            r1=h1-C@ps0
            maxodd=max(maxodd,np.max(abs(P@r1+r1)))
            ps1=psi(r1)
            # Exact finite-gamma remainder from all propagator products.
            rem=(h-h0-gamma*h1)/gamma**2
            second=gamma**2*rho@(rem-C@ps1)
            max2=max(max2,abs(d-second))
assert max(max1,max2,maxodd)<1e-12
print('20 deterministic nonreversible matrices, 3240 movie/test configurations')
print('full first identity max abs',max1,'second even parity identity',max2,'odd intermediate',maxodd)
