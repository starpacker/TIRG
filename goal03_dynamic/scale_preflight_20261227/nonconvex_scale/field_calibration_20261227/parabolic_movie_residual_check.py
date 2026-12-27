"""Deterministic full movie residual identity with exact bounded jumps; not physics."""
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(918);pts,wt=leggauss(64);er=0.;rat=0.
for root in range(50):
 n=7;A=rng.normal(size=(n,n));H=A.T@A/5
 A=rng.normal(size=(n,n));A=(A-A.T)/3;L=-H+A
 jumps=[np.diag(rng.uniform(.1,1,n))for _ in range(3)]
 gaps=[.08,.07,.05,.04];T=sum(gaps);lam=1/T;G=lam*np.eye(n)+H
 f=rng.normal(size=n);g=rng.normal(size=n)
 X=g.copy();U=g.copy();ut=[];ut_exact=[]
 for i,t in enumerate(gaps):
    ut.append(U.copy());ut_exact.append(X.copy())
    X=expm(t*L)@X;U=U+t*L@U
    if i<3:X=jumps[i]@X;U=jumps[i]@U
 target=f@X;V=f.copy();ve=f.copy();vu=[];vex=[]
 for i in reversed(range(4)):
    t=gaps[i];vu.append(V.copy());vex.append(ve.copy())
    V=V+t*L.T@V;ve=expm(t*L.T)@ve
    if i>0:V=jumps[i-1]@V;ve=jumps[i-1]@ve
 vu=vu[::-1];vex=vex[::-1];approx=f@U;inter=0.;pr=du=0.;start=0.
 for i,t in enumerate(gaps):
    for z,w in zip((pts+1)*t/2,wt*t/2):
       u=ut[i]+z*L@ut[i];v=vu[i]+(t-z)*L.T@vu[i]
       ru=L@ut[i]-L@u;rv=L.T@vu[i]-L.T@v
       ve=expm((t-z)*L.T)@vex[i]
       approx-=w*v@ru;inter-=w*(ve-v)@ru
       pr+=w*np.exp(2*lam*(T-start-z))*(ru@np.linalg.solve(G,ru))
       du+=w*np.exp(-2*lam*(T-start-z))*(rv@np.linalg.solve(G,rv))
    start+=t
 er=max(er,abs(target-approx-inter));bound=np.sqrt(pr*du)
 rat=max(rat,abs(target-approx)/bound)
 assert abs(target-approx)<=bound+1e-12
assert er<1e-12
print('50 arbitrary dissipative matrices, 4 gaps, 3 bounded positive jumps: identity max abs',er,'worst error/bound',rat)
