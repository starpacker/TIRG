"""Compress the energy test on a small subspace selected by the number of nonzero legs."""
from energy import *
from edge import decode
from scipy.sparse.linalg import LinearOperator
def test(k):
 idx,A,B=load(5)
 x,n,r,T=edge(idx)
 pts=decode(x)
 m=weights(idx)[1];freq=[sum(q[i] for i in p) for p in idx]
 lo=np.array([j for p,j in idx.items() if sum(i!=zero for i in p)<=k])
 hi=np.flatnonzero((pts!=zero).sum(1)<=k)
 R,D,E=[sparse.load_npz(root/'research267'/('tmp'+c+'.npz')) for c in 'RDE']
 G=sparse.bmat([[(A+.02*B)[lo][:,lo],T[hi][:,lo].T],[R[hi][:,lo],D[hi]@E[:,hi]-sparse.diags(r[hi])]],format='csr')
 M=np.sqrt(np.r_[m[lo],n[hi]])
 pol=[tuple(z) for z in np.array(list(idx),dtype=object)[lo]]+list(map(tuple,pts[hi]))
 t=np.r_[np.array(freq)[lo],r[hi]]
 N=sparse.diags(1/M)@G@sparse.diags(M)
 s=(N+N.T)*.5
 deg=np.array(list(map(len,pol)))
 for u in [1.,1.25,1.5,1.75,2.,2.25,2.5]:
  a,f=eigsh(s+sparse.diags(u*deg),k=1,which='LA',tol=1e-10,v0=np.eye(1,len(t))[0])
  f=f[:,0]
  print('legs',k,'u',u,'degree',deg@f**2,'energy',t@f**2,'L',f@(s@f),flush=True)
if __name__=='__main__':test(4)
