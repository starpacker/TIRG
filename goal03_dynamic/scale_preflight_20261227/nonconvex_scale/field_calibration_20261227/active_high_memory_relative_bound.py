"""Synthetic verification of high-block memory relative damping bound."""
import numpy as np,json
from pathlib import Path
def invroot(A):
    w,v=np.linalg.eigh(A);assert min(w)>0
    return (v/np.sqrt(w))@v.conj().T
def run():
    rng=np.random.default_rng(202612271040);maxratio=0.;maxlow=0.;rows=[]
    for i in range(200):
        n=3;m=5;hl=np.exp(rng.uniform(-2,2,n));hh=np.exp(rng.uniform(1,5,m))
        Hli=np.diag(1/hl);Hhi=np.diag(1/hh);omega=float(10**rng.uniform(-4,1));lam=float(min(hh))
        B=rng.normal(size=(n,m))*10**rng.uniform(-1,4)
        x=rng.normal(size=(n,n));L=x-x.T;x=rng.normal(size=(m,m));K=(x-x.T)*10**rng.uniform(-1,2)
        for sig in [1,-1]:
            Q0=np.linalg.inv(np.eye(m)-sig*K);Q=np.linalg.inv(np.eye(m)+1j*omega*Hhi-sig*K)
            S0=B@Q0@B.T;S=B@Q@B.T
            G0=np.eye(n)+B@Q0.conj().T@Q0@B.T;G=np.eye(n)+B@Q.conj().T@Q@B.T
            gi,g0=invroot(G),invroot(G0)
            a=np.linalg.norm(gi@(S-S0)@g0,2);ratio=a/(omega/lam)
            maxratio=max(maxratio,ratio);assert ratio<=1+1e-7
            M=np.eye(n)+1j*omega*Hli-sig*L+S;M0=np.eye(n)+1j*omega*Hli-sig*L+S0
            # Inverse difference bounded by damping factors; normalized inverse:
            # G^(1/2) (M^-1-M0^-1) G0^(1/2).
            gs=np.linalg.inv(gi);g0s=np.linalg.inv(g0)
            b=np.linalg.norm(gs@(np.linalg.inv(M)-np.linalg.inv(M0))@g0s,2);maxlow=max(maxlow,b/(omega/lam))
            assert b/(omega/lam)<=1+1e-6
            if i==0:rows.append(dict(sign=sig,omega=omega,lambda_H=lam,relative_memory=a,relative_low_resolvent=b))
    out=dict(scope='artificial skew matrices; no actual physical spectral estimate',seed=202612271040,max_relative_memory_over_bound=maxratio,max_low_resolvent_over_bound=maxlow,example=rows)
    Path('active_high_memory_relative_bound_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
