"""Synthetic finite-matrix complex-frequency active signed Schur identities."""
import numpy as np,json
from pathlib import Path
def run():
 rng=np.random.default_rng(202612271000);errs=np.zeros(5);maxratio=0.
 for i in range(160):
  n=3;d=8;H=np.diag(np.exp(rng.uniform(-2,2,d)));z=rng.normal(size=(d,d));K=(z-z.T)*10**rng.uniform(-2,2);omega=rng.uniform(-100,100)
  I=np.eye(d);invH=np.linalg.inv(H);Rplus=np.linalg.inv(I+1j*omega*invH-K);Rminus=np.linalg.inv(I+1j*omega*invH+K)
  B=K[:n,n:];L=K[:n,:n];G=K[n:,n:];Qp=np.linalg.inv(np.eye(d-n)+1j*omega*invH[n:,n:]-G);Qm=np.linalg.inv(np.eye(d-n)+1j*omega*invH[n:,n:]+G)
  Mp=np.eye(n)+1j*omega*invH[:n,:n]-L+B@Qp@B.T;Mm=np.eye(n)+1j*omega*invH[:n,:n]+L+B@Qm@B.T
  C=L-B@Qm@G@Qp@B.T;D=2*np.linalg.inv(Mp)@C@np.linalg.inv(Mm)
  Gp=np.eye(n)+B@Qp.conj().T@Qp@B.T;Gm=np.eye(n)+B@Qm.conj().T@Qm@B.T
  err=[np.max(abs(Mm-Mp-2*C)),np.max(abs(D-Rplus[:n,:n]+Rminus[:n,:n])),np.max(abs((Mp+Mp.conj().T)/2-Gp)),np.max(abs((Mm+Mm.conj().T)/2-Gm)),np.max(abs(Qm-Qp+2*Qm@G@Qp))]
  errs=np.maximum(errs,err)
  def root(A):
   w,v=np.linalg.eigh(A);return (v/np.sqrt(w))@v.conj().T
  gp,gm=root(Gp),root(Gm);x=rng.normal(size=n)+1j*rng.normal(size=n);y=rng.normal(size=n)+1j*rng.normal(size=n)
  bd=2*np.linalg.norm(gp@x)*np.linalg.norm(gm@y)*np.linalg.norm(gp@C@gm,2)
  if bd>0:maxratio=max(maxratio,float(abs(np.vdot(x,D@y))/bd))
 assert max(errs)<1e-9 and maxratio<=1+1e-12
 out=dict(scope='160 synthetic complex-frequency signed Schur identities, no actual spectral estimate',seed=202612271000,max_errors=errs.tolist(),max_bound_ratio=maxratio)
 Path('active_frequency_signed_schur_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
