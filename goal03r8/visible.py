"""Exhaust the one-curl four-leg channels of A at fixed cutoff."""
from pathlib import Path
from itertools import combinations_with_replacement,product
import sys,math
here8=Path(__file__).resolve().parent
root=here8.parent
sys.path.insert(0,str(root/'goal03r7'))
from propagate import B
from lift import model,load,edge,orb,gmres,LinearOperator,q,H,P
from dual import weights,forces
from edge import decode
import numpy as np
def possible():
 a=[H[v] for v in [(1,0,0),(1,1,0),(1,2,0)]]
 legs=sorted(a+[122-i for i in a])
 groups={}
 for (i,j),(k,l) in product(combinations_with_replacement(legs,2),repeat=2):
  if q[i]==q[j]:continue
  z=np.array(P[i])+P[j]
  if tuple(z) not in H or np.any(z+P[k]+P[l]):continue
  key=orb((H[tuple(z)],k,l))
  groups.setdefault(key,[]).append((i,j,k,l))
 return groups
def solve():
 groups=possible()
 ix=load(5)[0]
 _,adj,_,_,r=model()
 op=LinearOperator((len(r)-1,)*2,lambda x:-adj(np.r_[0.,x/r[1:]])[1:])
 Z=[];y=[]
 for tri,words in sorted(groups.items()):
  rhs=np.zeros(len(r))
  rhs[ix[tri]]=1.
  z,info=gmres(op,rhs[1:],rtol=5e-14,restart=60,maxiter=7)
  assert not info
  z=np.r_[0.,z/r[1:]]
  defect=rhs+adj(z)
  print('triad',sorted([sum(x*x for x in P[i]) for i in tri]),'multiplicity',len(words),'example',[P[i] for i in words[0]],'center',defect[0],'defect',abs(defect[1:]).max(),flush=True)
  if tri==orb(B):np.testing.assert_allclose(z,np.load(root/'goal03r7/triad.npz')['z'],atol=1e-14,rtol=1e-7)
  Z.append(z);y.append(defect[0])
 Z=np.stack(Z,axis=1)
 y=np.array(y)
 d,m,_,b=weights(ix)
 x,n,_,_=edge(ix)
 pts=decode(x)
 c=forces()
 def gram(z,w):return z.T@(w[:,None]*z)
 def price(l):
  return gram(Z[len(ix):],n*math.comb(5+l,l)*(q[pts]*c[l-2,pts]).sum(1))
 A=gram(Z[:len(ix)],b*(d==5))
 D=price(2)
 E=price(3)
 print('single limits',abs(y)/np.hypot(np.sqrt(A.diagonal())+np.sqrt(D.diagonal()),np.sqrt(E.diagonal())))
 from scipy.optimize import minimize_scalar
 def form(logt):
  t=np.exp(logt)
  G=(1+t)*A+(1+1/t)*D+E
  v=np.linalg.solve(G,y)
  return np.sqrt(v@y),v/max(abs(v))
 t=minimize_scalar(lambda x:-form(x)[0],bounds=(-14,14),method='bounded').x
 print('all-curl unsym limit',form(t),'t',np.exp(t))
 np.savez_compressed(here8/'visible.npz',Z=Z,y=y,tri=sorted(groups),A=A,D=D,E=E)
if __name__=='__main__':solve()
