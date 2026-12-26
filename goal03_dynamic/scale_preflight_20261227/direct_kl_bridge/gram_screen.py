"""Fixed original 123-mode camera geometry, frozen physical drift Jacobian at archived Gaussian fields.
This is a local linear surrogate condition-number diagnostic, not a physical path result.
"""
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from scipy.linalg import solve_continuous_lyapunov,expm
root=Path('/tmp/tirg-active/goal03_dynamic');here=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'density_replica'))
from pilot import u,q,modes
from itertools import product
keys=tuple(sorted(tuple(map(int,k)) for k in u));idx={k:i for i,k in enumerate(keys)};N=len(keys);assert N==123
map0=np.array([list(map(tuple,u)).index(k)for k in keys]);K=np.array([9*sum(a*a for a in k)for k in keys])
cams={'A':[(1,0,0),(1,1,0),(1,2,0)],'B':[(1,0,0),(1,1,0),(2,1,0)]}
for k,v in cams.items():cams[k]=sorted(v+[tuple(-x for x in z)for z in v])
noise=json.load(open('/tmp/tirg-active/goal03r4_next/baseline.json'))['development']['camera_noise']
nav=dict(zip([9,18,45],noise))
z=np.load('/tmp/tirg-certificate-20261226/residual_reference_eval.npz')['z'][:24]
Y=modes(z)[:,map0].copy();Y[:,idx[(0,0,0)]]+=.824
dif=[[tuple(a-b for a,b in zip(k,l))for l in keys]for k in keys]
def jac(X):
 conv={}
 for i,k in enumerate(keys):
  for j,l in enumerate(keys):
   t=tuple(a+b for a,b in zip(k,l));conv[t]=conv.get(t,0)+X[i]*X[j]
 J=-np.diag(1+K).astype(complex)
 for i,k in enumerate(keys):
  for j,l in enumerate(keys):
   n=dif[i][j];J[i,j]-=.5*conv.get(n,0)
   if n in idx:
    J[i,j]+=.02*(K[idx[n]]+K[j]-K[i])*X[idx[n]]
 # Fourier-real subspace consistency and global contraction lower test (diagnostic).
 assert np.max(abs(J-J[::-1,::-1].conj()))<1e-10
 assert np.linalg.eigvalsh((J+J.conj().T)/2+np.diag(1+.136*K))[-1]<1e-8
 return J
def gram(J,c):
 O=np.array([idx[k]for k in cams[c]]);C=solve_continuous_lyapunov(J,-2*np.eye(N))
 assert np.max(abs(J@C+C@J.conj().T+2*np.eye(N)))<1e-8
 C=(C+C.conj().T)/2
 U=expm(J*.004);E=[C]
 for _ in range(4):E.append(U@E[-1])
 block=[]
 for i in range(5):
  row=[]
  for j in range(5):
   M=E[i-j] if i>=j else E[j-i].conj().T
   a=M[np.ix_(O,O)]
   if i==j:a=a+np.diag([nav[K[k]]for k in O])
   row.append(a)
  block.append(row)
 G=np.block(block);lam=np.linalg.eigvalsh(G)
 assert lam[0]>min(noise)
 return [float(lam[0]),float(lam[-1]),float(lam[-1]/lam[0])]
out={'scope':'original A/B camera Jacobian local-frozen Gaussian surrogate only, no physical path or KL', 'n':len(Y),'cameras':{}}
res={k:[]for k in cams}
for X in Y:
 J=jac(X)
 for k in cams:res[k].append(gram(J,k))
for k,r in res.items():
 a=np.array(r);out['cameras'][k]={'min_eigen_min':float(a[:,0].min()),'max_eigen_max':float(a[:,1].max()),'condition_min_med_max':[float(a[:,2].min()),float(np.median(a[:,2])),float(a[:,2].max())]}
out['universal_gram_condition_bound']=float((5+max(noise))/min(noise))
(here/'gram_screen.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
