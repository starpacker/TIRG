from spectral import k,q
import numpy as np
M=np.sum(1-1/q)
A=9*k@k.T/np.sqrt(q[:,None]*q)
mask=np.linalg.norm(k[:,None]+k[None],axis=-1)<=3
B=A*mask
h=4*M*(1-1/q)+8*(B*B).sum(1)
print('trace Hess',sum(h**2))
index={tuple(x):i for i,x in enumerate(k)}
I=np.arange(len(k))
tot=0
for a,x in enumerate(k):
 for b,y in enumerate(k):
  cs=np.array([index.get(tuple(-x-y-z),-1) for z in k])
  valid=cs>=0
  c=cs[valid]
  d=I[valid]
  T=8*(B[a,b]*B[c,d]+B[a,c]*B[b,d]+B[a,d]*B[b,c])
  tot+=T@T
print('total tensor norm',tot, 'bound',.5e-14*(sum(h**2)+.5*tot),'gaussian',.5e-14*(sum(h**2)+tot/12))
