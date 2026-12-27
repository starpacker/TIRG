"""Synthetic checks of exact active stationary resolvent Schur cancellation.
Not a physical/scale simulation or an actual spectral-growth certificate.
"""
import numpy as np,json
from pathlib import Path
def schur(K,n):
    B=K[:n,n:];L=K[:n,:n];H=K[n:,n:];I=np.eye(len(H))
    Q=np.linalg.inv(I-H);D=(Q+Q.T)/2;E=(Q-Q.T)/2
    G=np.eye(n)+B@D@B.T;J=L-B@E@B.T
    v,U=np.linalg.eigh(G);Gi=(U/np.sqrt(v))@U.T
    W=Gi@J@Gi;R=Gi@np.linalg.inv(np.eye(n)-W)@Gi
    return R,G,J,W,Q
def audit():
    rng=np.random.default_rng(202612270980);maxerr=np.zeros(5)
    for i in range(100):
        n=3;d=8;A=rng.normal(size=(d,d));K=(A-A.T)*10**rng.uniform(-1,1);I=np.eye(d)
        R,G,J,W,Q=schur(K,n);R0=np.linalg.inv(I-K)[:n,:n]
        v,U=np.linalg.eigh(G);Gi=(U/np.sqrt(v))@U.T
        S=2*Gi@W@np.linalg.inv(np.eye(n)-W@W)@Gi
        x=rng.normal(size=n);u=R@x;B=K[:n,n:];y=-Q@B.T@u
        e=[np.max(abs(R-R0)),np.max(abs(S-R0+R0.T)),abs(u@u+y@y-u@x),max(0,np.linalg.norm(S,2)-1/v.min()),np.max(abs((Q+Q.T)/2-Q.T@Q))]
        maxerr=np.maximum(maxerr,e)
    assert max(maxerr)<1e-10
    # An explicit nondecaying family despite large negative skew cross term.
    J0=np.array([[0.,-1.],[1.,0.]])
    rows=[]
    for b in [1.,10.,100.,1000.]:
        G=1+b*b/(1+b*b);k=b**3/(1+b*b)+G
        K=np.block([[k*J0,b*np.eye(2)],[-b*np.eye(2),b*J0]])
        R,Gm,J,W,Q=schur(K,2);v=float(np.linalg.norm(R-R.T,2))
        assert abs(v-1/G)<1e-10
        rows.append(dict(b=b,negative_cross_term=b**3/(1+b*b),damping=G,signed_low_response_norm=v))
    out=dict(scope='100 synthetic skew matrices and nondecaying counterexample family; no physical active data',seed=202612270980,max_errors=maxerr.tolist(),counterexample=rows)
    Path('active_signed_resolvent_schur_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
