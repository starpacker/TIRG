"""Necessary condition for a scalar form bound on the Gaussian relative density."""
from pathlib import Path
import sys
here9=Path(__file__).resolve().parent
root=here9.parent
sys.path.insert(0,str(root/'research267'))
from factor import *
from dual import weights
from scipy.sparse.linalg import eigsh
def pair(N):
 idx,A,B=load(5)
 if N<=5:
  into=[i for p,i in idx.items() if len(p)<=N]
  mat=(A+.02*B)[into][:,into].tocsr()
  ix={p:i for i,p in enumerate(p for p in idx if len(p)<=N)}
  m=weights(ix)[1]
  freq=np.array([sum(q[j] for j in p) for p in ix])
  M=sparse.diags(1/np.sqrt(m))@mat@sparse.diags(np.sqrt(m))
  return (M+M.T)*.5,freq
def search(N):
 M,t=pair(N)
 def probe(u):
  S=M+sparse.diags(u*t)
  a,v=eigsh(S,k=1,which='LA',tol=1e-10,v0=np.eye(1,len(t))[0])
  f=v[:,0]
  return a[0]/u,t@f**2,f@(M@f)
 lo=.02;hi=.55
 for _ in range(11):
  u=(lo+hi)/2
  b,d,p=probe(u)
  print('degree',N,'u',u,'K',b,'energy',d,'symmetric generator',p,flush=True)
  if p>0:lo=u
  else:hi=u
if __name__=='__main__':
 for N in (3,4,5):search(N)
