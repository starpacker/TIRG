# Deterministic arithmetic identity and synthetic nonphysical sanity checks only.
import numpy as np,json
rng=np.random.default_rng(9029)
def bound(z,n=None):
 amp=np.abs(z); u=np.divide(z,amp,out=np.ones_like(z),where=amp>0)
 W=amp*amp[:,::-1]
 R=np.sum((amp-amp[:,::-1])**2)
 a=u*u[:,::-1]*np.conj(u[:,2,None])**2
 curv=np.sum(W*np.abs(a-1)**2)
 if n is None:
  theta=u[:,2]**2
  candidate=np.sum(np.abs(z-theta[:,None]*np.conj(z[:,::-1]))**2)
  return float(R+curv),float(candidate)
 K=np.prod((u[:,2]**2)**n); arg=np.angle(K)
 roots=[np.exp(-1j*arg/l)for l in n]
 fees=np.array([W[k].sum()*abs(roots[k]-1)**2 for k in range(len(n))])
 i=int(np.argmin(fees));d=np.ones(len(n),complex);d[i]=roots[i];theta=u[:,2]**2*d
 assert abs(np.prod(theta**n)-1)<1e-12
 candidate=np.sum(np.abs(z-theta[:,None]*np.conj(z[:,::-1]))**2)
 return float(R+2*curv+2*fees[i]),float(candidate)
max_excess=-1
for n in [None,(1,-2,1),(1,1,-1)]:
 for _ in range(250):
  m=2 if n is None else 3
  z=(rng.normal(size=(m,5))+1j*rng.normal(size=(m,5)))*np.exp(rng.normal(size=(m,5)))
  if _%10==0:z[:,2]=0
  b,d=bound(z,n)
  assert d<=b+1e-10*max(1,b)
  max_excess=max(max_excess,d-b)
t=np.arange(5)
z=np.array([1e8*np.exp(1j*(.3+.7*t)),1e7*np.exp(1j*(-.5+.4*t))])
b,d=bound(z)
assert d<1e-12*max(1,np.sum(abs(z)**2))
print(json.dumps({'scope':'only deterministic inequality and synthetic nonphysical sanity','random_checks':750,'max_candidate_minus_bound':max_excess,'huge_linear_phase_two_mode_candidate':d,'huge_linear_phase_total_power':float(np.sum(abs(z)**2))},indent=2))
