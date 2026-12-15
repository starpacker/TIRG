"""Joint lower test of the active eighth-degree residual after the Poisson solve."""
from pair import *
from factor import checked
from edge import decode
from dual import forces
from fractions import Fraction
def blocks(a):
 return np.array_split(a,1+len(a)//4096)
def direct(u):
 f,g=drift(U),drift(V)
 A,B=[np.array([p for p,x in d.items() if len(p)==4 and x[1]]) for d in (f,g)]
 b=np.array([weights(z) for z in B]);y=np.array([g[tuple(z)][1] for z in B])
 Z=np.zeros((len(u),2))
 for ix in np.array_split(A,500):
  a=np.array([weights(z) for z in ix]);x=np.array([f[tuple(z)][1] for z in ix])
  codes=canon(np.column_stack((np.repeat(ix,len(B),axis=0),np.tile(B,(len(ix),1)))))
  pos=np.searchsorted(u,codes)
  keep=np.flatnonzero(u[pos.clip(max=len(u)-1)]==codes)
  val=(2*x[:,None,None]*y[None,:,None]*(b[None,:,:]-a[:,None,:])).reshape(-1,2)
  np.add.at(Z,pos[keep],val[keep])
 return Z
def solve():
 ix=load(5)[0];x,n,_,_=edge(ix);d=decode(x)
 assert (np.diff(x)>0).all()
 data=np.load(here6/'static.npz');y=data['y'];Z=data['z'][len(ix):]
 pay=n*(q[d]*forces()[1,d]).sum(1)
 ids=np.argsort(-pay*((Z/y)**2).sum(1))[:500]
 a=np.column_stack((np.repeat(d[ids],62,axis=0),np.tile(np.column_stack((np.arange(62),122-np.arange(62))),(len(ids),1))))
 u=np.unique(np.concatenate([canon(t) for t in blocks(a)]))
 p=u[:,None]//(128**np.arange(8))%128
 c=np.concatenate([checked(t) for t in blocks(p)])
 fac=n*q[d].prod(1)
 sol=np.zeros((len(u),2))
 for sel in it.combinations(range(8),3):
  xyz=np.array(P)[p[:,sel]].sum(1)
  j=np.flatnonzero((xyz*xyz).sum(1)<=9)
  add=np.array([H[tuple(t)] for t in xyz[j]])
  pts=np.column_stack((np.delete(p[j],sel,axis=1),add))
  code=np.concatenate([canon(b) for b in blocks(pts)])
  i=np.searchsorted(x,code);assert np.all(x[i]==code)
  sol[j]-=Z[i]*(fac[i]/c[j])[:,None]
 D=direct(u)
 scale=np.sqrt(c/q[p].prod(1))[:,None]
 joined=(sol+D)*scale
 for name,W in [('direct selected',D*scale),('Poisson selected',sol*scale),('joint',joined)]:
  v=np.linalg.solve(W.T@W,y)
  print(name,len(u),np.linalg.norm(W,axis=0)/y,1/np.sqrt(y@v),v/v[0])
 np.savez_compressed(here6/'joint8.npz',X=joined,y=y,u=u)
if __name__=='__main__':solve()
