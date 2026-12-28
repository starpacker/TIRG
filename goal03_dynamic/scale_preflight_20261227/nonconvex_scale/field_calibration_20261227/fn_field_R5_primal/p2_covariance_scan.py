"""Deterministic diagnostic for positive independent Gaussian covariance splits."""
from p2_partition_scan import *
def rough_groups(c,groups):
 A=(a+c-2*R)/2;G=A*A/(4*U);v=A*x*x-U*x**4-G
 for m,lam in groups:
  g=np.exp(-x*x/(2*m))/np.sqrt(2*np.pi*m)*dx
  w=fftconvolve(np.exp(lam*v),g,'same');v=np.log(np.clip(w,1e-300,1))/lam
 z=np.sum(np.exp(v-c*x*x/2))*dx*np.sqrt(c/(2*np.pi))
 return np.exp((.5*sum(np.log((k+a)/(k+c))for k in K)+G+np.log(z))/2-np.log(Z))
def staircase(c,k0=None):
 # Gaussian independent increments: each layer fills residual variance up to
 # the next shell level over all modes whose variance is at least that value.
 vals=np.array([1/(k+c)for k in ks]);prev=0;out=[]
 for j,(k,v) in enumerate(zip(ks,vals)):
  n=sum(cnt[t]for t in ks[j:]);d=v-prev;prev=v
  out.append((d*n,1/n))
 return out
def group_cov(c,groups):
 s={k:1/(k+c)for k in ks};out=[]
 for g in groups:
  m=sum(cnt[k]*s[k]for k in g);out.append((m,max(s[k]for k in g)/m))
 return out
if __name__=='__main__':
 best=(1e99,None)
 for c in [1.,1.4,1.6,1.8,1.9,2.,2.2,2.5,3.]:
  z=rough_groups(c,staircase(c));print('STAIR',z,c,flush=True)
  if z<best[0]:best=(z,('stairs',c))
 # contiguous disjoint partitions all 2 or3 groups, selected fixed c grid
 for c in [1.6,1.9,2.2]:
  opts=[]
  for n in [2,3,4]:
   for cs0 in combinations(ks[1:],n-1):
    g=partition(list(cs0)+[0])
    z=rough_groups(c,group_cov(c,g));opts.append((z,cs0))
   v=min(opts);print('DISJOINT',c,n,v,flush=True)
   if v[0]<best[0]:best=(v[0],('disjoint',c,v[1]))
 print('BEST',best,flush=True)
