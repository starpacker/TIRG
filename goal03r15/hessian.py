"""Synthetic Gaussian integrals of the leading quadratic form, not paths or bounds."""
from probe import *
def distribution(k,ns=1024):
 v,q,T=geometry(k)
 T=np.concatenate([T[:,p] for p in permutations(range(3))])
 pos=np.where((v[:,0]*49+v[:,1]*7+v[:,2])>0)[0]
 l=len(pos)
 assert len(v)==2*l
 n=len(v)
 # Real orthonormal field basis. Positive half waves and conjugates.
 B=np.zeros((n,n),complex)
 B[pos,np.arange(l)]=1
 B[pos,l+np.arange(l)]=1j
 B+=B[::-1].conj()
 B/=np.sqrt(2*(float(r)+q))[:,None]
 C=np.zeros((n,n,n))
 np.add.at(C,tuple(T.T),3/len(T))
 W=np.einsum('ijk,ia,jb,kc->abc',C,B,B,B,optimize=True)
 assert abs(W.imag).max()<1e-12
 W=W.real
 rng=np.random.default_rng(20261215)
 out=[]
 for j in range(0,ns,128):
  Z=rng.standard_normal((min(128,ns-j),n))
  out.extend(np.linalg.eigvalsh(np.einsum('ijk,nk->nij',W,Z,optimize=True))[:,-1])
 return np.array(out)
if __name__=='__main__':
 for k in L:
  e=distribution(k,4096)
  print(k,'T center',float(forcing(k)),'quadratic percentiles',np.quantile(e,[0,.1,.5,.9,.99,1]),'charge',-float(forcing(k))/np.median(e))
