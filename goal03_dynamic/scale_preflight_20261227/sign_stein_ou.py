"""Parity-lift benchmark: sign averaging strong mode creates common factor exactly.
Use same weak OU mode and same noisy camera as stein_ou.py. No new physical data."""
import numpy as np, scipy.linalg as la, json
from pathlib import Path
# Reuse Gaussian moment routine without running the previous driver
s=Path('stein_ou.py').read_text().split('rows=[one(')[0];ns={};exec(s,ns)
mixmom=ns['mixmom'];h=.3;times=np.arange(5)*h;noise=.1;a=1.7
def cov(om):
 C=np.zeros((10,10))
 for i,t in enumerate(times):
  for j,s in enumerate(times):
   d=t-s;u=om*d
   C[2*i:2*i+2,2*j:2*j+2]=np.exp(-a*abs(d))/a*np.array([[np.cos(u),-np.sin(u)],[np.sin(u),np.cos(u)]])
 return C
def one(g):
 # The independent stronger +/-g block cancels from the lifted sign mixture likelihood ratio.
 # Camera sees the weak g² block only; exact same P_C,Q_C as original A benchmark.
 O=np.hstack([np.eye(10),np.eye(10)])
 P=la.block_diag(cov(g*g),noise**2*np.eye(10));Q=la.block_diag(cov(-g*g),noise**2*np.eye(10))
 C0=la.block_diag(cov(0),noise**2*np.eye(10));L=la.cholesky(C0,lower=True);R=la.solve_triangular(L,np.eye(20),lower=True)
 U=la.qr((O@L).T,mode='full')[0];S=U.T@R@P@R.T@U;T=U.T@R@Q@R.T@U
 Sp=la.inv(S);Tp=la.inv(T);B=(Tp-Sp)/4;c=(np.linalg.slogdet(T)[1]-np.linalg.slogdet(S)[1])/4
 k=10;Phi=np.zeros_like(B);Phi[:k,:k]=B[:k,:k];cc=c+np.trace(B[k:,k:]);V=np.zeros_like(B);V[k:,:k]=-2*B[k:,:k];V[k:,k:]=-B[k:,k:]
 D=np.eye(20)-(Sp+Tp)/2;E=(Tp-Sp)/2;sym=lambda X:(X+X.T)/2
 FD=sym(V.T@D);FE=sym(V.T@E)
 pp=np.sqrt(mixmom(Phi,cc,S,T,2));err=np.sqrt(mixmom(B,c,S,T,6))/3+np.sqrt(mixmom(FD,0,S,T,2))+(mixmom(B,c,S,T,4)*mixmom(FE,0,S,T,4))**.25
 Pm=O@P@O.T;Qm=O@Q@O.T
 # Numerically stable exact KL from generalized eigenvalues, not trace minus dimension.
 lam=la.eigvalsh(Pm,Qm);I=.5*np.sum((lam-1)-np.log1p(lam-1))
 BC=(la.inv(Qm)-la.inv(Pm))/4;C=(np.linalg.slogdet(Qm)[1]-np.linalg.slogdet(Pm)[1])/4
 fee=2/3*mixmom(BC,C,Pm,Qm,4);lo=2*max(0,pp-err)**2;hi=2*(pp+err)**2+fee
 lowerJ=max(0.,np.trace(Phi@(S-T))-pp**2);qlo=2*lowerJ;qhi=2*(lowerJ+err**2)+fee
 assert lo<=I+2e-13 and I<=hi+2e-13 and qlo<=I+2e-13 and I<=qhi+2e-13
 return dict(g=g,exact_KL=I,relative_residual=err/pp,KL_interval=[lo,hi],ratio=hi/lo,quadratic_interval=[qlo,qhi],quadratic_ratio=qhi/qlo)
rows=[one(g)for g in [.2,.1,.05,.02,.01,.005,.002]]
for r in rows:print(r)
Path('sign_stein_ou.json').write_text(json.dumps({'scope':'Gaussian parity-lift independent block calibration only; no 3D inference','rows':rows},indent=2)+'\n')
