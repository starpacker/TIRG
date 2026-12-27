"""Deterministic algebraic finite-dimensional checks, not a physical model."""
import numpy as np
from static_harmonic_skew_trial import features,S,CLOSURE
rng=np.random.default_rng(11);m=0.
for cam in CLOSURE:
 x=rng.normal(size=(3,6))*.1;b=rng.normal(size=(3,6))*.2;J=rng.normal(size=(3,6,6));G=J@J.transpose(0,2,1);f,l,e=features(x,b,G,cam)
 h=1e-4
 def value(x):return features(x,b,G,cam)[0]
 fd=(value(x+h*b)-value(x-h*b))/(2*h)
 for i in range(6):fd+=(value(x+h*J[:,:,i])-2*f+value(x-h*J[:,:,i]))/h**2
 m=max(m,float(np.max(np.abs(fd-l))))
assert m<.01
worst=0
for i in range(100):
 n=9;k=3;U=rng.normal(size=(n,n));H=U.T@U;U=rng.normal(size=(n,n));A=U-U.T
 G=.2*np.eye(n)+H;M=G-A;D=M[k:,k:];R=np.linalg.inv(D);Gh=G[k:,k:]
 S0=M[:k,:k]-M[:k,k:]@R@M[k:,:k]
 Fp=np.r_[np.eye(k),rng.normal(size=(n-k,k))];Fm=np.r_[np.eye(k),rng.normal(size=(n-k,k))]
 rp=-(M@Fp)[k:,:];rm=-(M.T@Fm)[k:,:]
 T=Fm.T@M@Fp;delta=-rm.T@R@rp
 worst=max(worst,np.max(abs(S0-T-delta)))
 assert np.all(np.abs(delta)<=np.outer(np.sqrt(np.diag(rm.T@np.linalg.solve(Gh,rm))),np.sqrt(np.diag(rp.T@np.linalg.solve(Gh,rp))))+1e-10)
assert worst<1e-10
print('Generator finite-difference max abs',m,'Schur primal-dual 100 matrix identity max abs',worst)
