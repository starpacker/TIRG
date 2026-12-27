"""Deterministic finite-matrix algebra check of exact positive modulus identity."""
import numpy as np
rng=np.random.default_rng(2712);err=0;gap=0
for i in range(200):
 X=rng.normal(size=(8,8));H=X.T@X+.1*np.eye(8);Y=rng.normal(size=(8,8));A=Y-Y.T
 lam=float(np.exp(rng.normal()));G=lam*np.eye(8)+H;L=-H+A
 h=rng.normal(size=8);u=lam*np.linalg.solve(lam*np.eye(8)-L,h)
 exact=h@h-h@u
 trial=u+rng.normal(size=8)*.1
 Q=np.linalg.norm(h-trial)**2+trial@H@trial/lam
 r=lam*h-(lam*np.eye(8)-L)@trial
 R=np.sqrt(r@np.linalg.solve(G,r)/lam)
 err=max(err,abs(exact-(np.linalg.norm(h-u)**2+u@H@u/lam)))
 gap=max(gap,abs(np.sqrt(exact)-np.sqrt(Q))-R)
assert err<1e-10 and gap<1e-10
print('200 exact positive modulus identities max error',err,'max bound violation',gap)
