"""Independent sparse-field convolution check of centered mass odd source."""
from odd_mass_polynomials import *
import numpy as np
from itertools import combinations_with_replacement
from collections import Counter
rng=np.random.default_rng(202612270426)
keys=fh.vectors;ix={k:j for j,k in enumerate(keys)};Ks=np.array([hd.K[x]for x in keys],float)
N=13;coords=tuple((np.array(keys)[:,d]%N).astype(int)for d in range(3))
def field(w):
 z=np.zeros((N,N,N),complex);z[coords]=w
 return (np.fft.ifftn(z).real*N**3)
def mode(z):return (np.fft.fftn(z)/N**3)[coords]
err=0.
for _ in range(12):
 ids=rng.choice(np.arange(62,123),3,replace=False).tolist()+[61]
 Y=np.zeros(123,complex)
 for i in ids:
  Y[i]=rng.normal()*.15+(0 if i==61 else 1j*rng.normal()*.15);Y[122-i]=Y[i].conjugate()
 y=field(Y);ky=field(Ks*Y);sq=mode(y*y)
 G=float(g)*(mode(y*ky)-Ks*sq/2)-float(b)*sq/2;G[61]-=float(b+b**3/6)
 be=-(1+Ks+float(b*b/2))*Y-mode(y**3)/6
 Ao_grad=float(c)/2*sq;Ao_grad[61]+=float(a0)
 direct=float(c)*123*Y[61]+np.vdot(Ao_grad,be)+float(ae)*np.vdot(Y,G)
 H=[keys[i]for i in np.flatnonzero(abs(Y)>0)]
 ans=0j
 for d in (1,3,5):
  for W in combinations_with_replacement(H,d):
   if total(W)!=O:continue
   ans+=float(ordinary(W)*fac(d)/multi(W))*np.prod([Y[ix[k]] for k in W])
 err=max(err,abs(ans-direct))
assert err<1e-10
print('PASS 12 sparse full-cutoff fields, direct projected physical odd source agrees',err)
