"""Local frozen Jacobian diagnostic for B−2(U−Plo−Slo), not a uniform bound."""
import os,json,sys
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'euler_development'))
from pilot_forward import rows,lin,base,q,K,keys,idx,obs,hidden
sys.path.insert(0,'/tmp/tirg-active/goal03_dynamic/density_replica')
from pilot import u,modes
mp=np.array([list(map(tuple,u)).index(tuple(k))for k in keys]);Y=modes(np.load('/tmp/tirg-certificate-20261226/residual_reference_eval.npz')['z'][:24])[:,mp].copy();Y[:,61]+=.824
dif=[[tuple(a-b for a,b in zip(k,l))for l in keys]for k in keys]
def jac(X):
 conv={}
 for i,k in enumerate(keys):
  for j,l in enumerate(keys):
   t=tuple(a+b for a,b in zip(k,l));conv[t]=conv.get(t,0)+X[i]*X[j]
 J=-np.diag(1+K).astype(complex)
 for i,k in enumerate(keys):
  for j,l in enumerate(keys):
   d=dif[i][j];J[i,j]-=.5*conv.get(d,0)
   if d in idx:J[i,j]+=.02*(K[idx[d]]+K[j]-K[i])*X[idx[d]]
 return J
out=[];real=[]
for X in Y:
 J=jac(X);y=X.copy();y[61]-=.824
 V=-np.diag(lin).astype(complex)
 for t in rows:
  k,i,j=int(t['k']),int(t['i']),int(t['j']);v=t['u']-t['p'];V[k,i]+=v*y[j];V[k,j]+=v*y[i]
 B=J-2*V
 assert np.max(abs(B-B[::-1,::-1].conj()))<1e-10
 T=B[np.ix_(hidden,hidden)]
 out.append([np.linalg.eigvalsh((T+T.conj().T)/2)[-1],np.linalg.norm(B[np.ix_(obs,hidden)],ord=2)])
 real.append([np.linalg.norm(J[np.ix_(obs,hidden)],ord=2),np.linalg.norm(2*V[np.ix_(obs,hidden)],ord=2)])
s=np.array(out)
ret=dict(scope='24 archived Gaussian fields, local low-Hodge modeled reverse and original physical Jacobian, not uniform or actual full model',hidden_max_sym=[float(s[:,0].min()),float(s[:,0].max())],cross_operator=[float(s[:,1].min()),float(np.median(s[:,1])),float(s[:,1].max())],true_forward_cross_max=float(np.max(np.array(real)[:,0])),correction_cross_max=float(np.max(np.array(real)[:,1])))
(here/'model_cross_screen.json').write_text(json.dumps(ret,indent=2));print(ret)
