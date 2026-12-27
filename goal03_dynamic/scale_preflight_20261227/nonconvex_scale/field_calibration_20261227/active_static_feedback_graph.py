"""Synthetic exact static Schur graph compression and alignment defect."""
import numpy as np,json
from pathlib import Path
def ir(A):
    q,v=np.linalg.eigh(A);return (v/np.sqrt(q))@v.T
def run():
    rng=np.random.default_rng(202612271050);err=np.zeros(5);maxratio=0.
    for j in range(200):
        n=3;m=7;B=rng.normal(size=(n,m))*10**rng.uniform(-1,3);x=rng.normal(size=(n,n));L=x-x.T;x=rng.normal(size=(m,m));K=x-x.T
        Q=np.linalg.inv(np.eye(m)-K);D=Q.T@Q;G=np.eye(n)+B@D@B.T;Gi=ir(G);Di=np.linalg.eigh(D);Dh=(Di[1]*np.sqrt(Di[0]))@Di[1].T
        E=Dh@B.T@Gi;F=np.vstack([np.eye(n),-Q@B.T])@Gi;big=np.block([[L,B],[-B.T,K]])
        W0=Gi@L@Gi;W=W0-E.T@K@E;R=K@E-E@W0
        W2=np.linalg.solve(G,W0)-E.T@R
        err=np.maximum(err,[np.max(abs(F.T@F-np.eye(n))),np.max(abs(F.T@big@F-W)),np.max(abs(E.T@E-np.eye(n)+np.linalg.inv(G))),np.max(abs(W-W2)),np.max(abs(W+W.T))])
        p=rng.normal(size=n);bd=np.linalg.norm(np.linalg.solve(G,W0@p))+np.linalg.norm(E.T@R@p);rr=np.linalg.norm(W@p)/bd if bd else 0
        maxratio=max(maxratio,rr);assert rr<=1+1e-10
    assert max(err)<1e-8
    out=dict(scope='synthetic static skew graph compression, no actual spectral certificate',seed=202612271050,max_errors=err.tolist(),max_alignment_bound_ratio=maxratio)
    Path('active_static_feedback_graph_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
