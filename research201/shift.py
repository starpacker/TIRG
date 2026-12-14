from itertools import product
import numpy as np
O=[(s,j*s,0) for s in (1,-1) for j in range(3)]
H={p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9 and p not in O}
def n(i,j):
 d=tuple(x-y for x,y in zip(i,j))
 if i==j:return 1000000
 def steps(x):
  if x not in H:return 0
  return 1+steps(tuple(u+v for u,v in zip(x,d)))
 return max(map(steps,H))
N=np.array([[n(i,j) for j in O] for i in O])
print(N)
print(np.linalg.eigvalsh(np.cos(np.pi/(N+1))))
from mpmath import iv
iv.dps=32
R=iv.mpf
v=np.linalg.eigh(np.cos(np.pi/(N+1)))[1][:,-1]
v=list(map(abs,np.rint(v*10000).astype(int).tolist()))
print(v)
for i in range(6):
 assert sum(v[j]*(1 if i==j else iv.cos(iv.pi/int(1+N[i,j]))) for j in range(6))<v[i]*R('4.694')
