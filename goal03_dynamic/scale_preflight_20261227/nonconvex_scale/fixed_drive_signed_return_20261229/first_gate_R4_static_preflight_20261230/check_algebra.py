import numpy as np, sys

from static_preflight import Model,R,V,RS,TAUS,H
m=Model(); x=np.zeros((4,4,m.N),complex)
# Deterministic constant field only; no Brownian draws, no time step.
q=.7; x[:,:,m.i0]=q*np.sqrt(R); v=m.obs(x)
assert np.max(abs(v[...,0]-q))<1e-14
assert np.max(abs(v[...,1:8]))<1e-14
assert np.max(abs(v[...,9]-(-TAUS[:,None]*q-q**3/18)))<1e-14
assert np.max(abs(v[...,11]-m.c*(m.N-1)/V))<1e-14
# Single known real Fourier cosine: eta=cos(x1).
idx=np.flatnonzero(np.all(m.keys==[1,0,0],axis=1))[0]
x[:,:,idx]=np.sqrt(R)/2;x[:,:,m.N-1-idx]=np.sqrt(R)/2;v=m.obs(x)
assert np.max(abs(v[...,1]-.5))<1e-14
assert np.max(abs(v[...,2]-1/(2*R*R)))<1e-14
assert np.max(abs(v[...,3]))<1e-14
assert np.max(abs(v[...,4]-3/8))<1e-14
assert np.max(abs(v[...,5]-1/8))<1e-14
ac,bc,cc=m.coeff(H);af,bf,cf=m.coeff(H/2)
assert np.max(abs(cf**2*(af**2+1)-cc**2))<1e-16
print("PASS deterministic constants, cosine, paired OU variance. Zero physical integration.")
