import numpy as np
from itertools import product
K=np.array([x for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9])
d=np.sum((K[:,None]+K[None,:]+6)*[1,13,169],axis=-1)
def conv(a,b):return np.bincount(d.ravel(),(a[:,None]*b).ravel(),minlength=13**3)
a=np.ones(123)/np.sqrt(123)
for _ in range(100):
 W=conv(a,a)[d]; a=W@a;a/=np.linalg.norm(a)
print(a@W@a,np.unique(np.round(a,6)))
n=conv(a,a)[d]/np.outer(a,a)
print(np.linalg.eigvalsh(n)[-12:])
print('n0',conv(a,a).max())
for f in [lambda x:x, lambda x:x**2]:
 N=conv(np.ones(123),np.ones(123))
 for c in (30,40,50,60,70,80):
  print(c,c+np.maximum(0,1-c/np.maximum(1,N)).sum())
 break
