"""Deterministic signed paired residual identity; no physical trajectory generation."""
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(391);q,w=leggauss(24);t=.3;s=t*(q+1)/2;w=w*t/2;worst=0
for k in range(60):
 n=5;B=rng.normal(size=(n,n));H=B.T@B/3;B=rng.normal(size=(n,n));A=(B-B.T)/2;L=-H+A
 f=rng.normal(size=n);g=rng.normal(size=n);V=L+rng.normal(size=(n,n))*.2
 def u(x,a):return x+a*V@x
 def r(x,a):return V@x-L@u(x,a)
 real=f@expm(t*L)@g-g@expm(t*L)@f
 trial=sum(ww*(u(f,t-a)@L@u(g,a)-(L@u(f,t-a))@u(g,a))for a,ww in zip(s,w))
 pair=0.
 for b,wb in zip(s,w):
  d=t-b
  for a,wa in zip(d*(q+1)/2,d*w/t):
   h=t-a-b;T=expm(h*L)
   pair+=wa*wb*(r(f,a)@(T-T.T)@r(g,b)+2*((A@u(f,a))@T@r(g,b)-r(f,a)@T.T@(A@u(g,b))))
 worst=max(worst,abs(real-trial-pair))
assert worst<1e-12,worst
print('60 deterministic matrix identities, max absolute signed paired error',worst)
