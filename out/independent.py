import numpy as np
from itertools import product
# No signed orbit reduction. Check the null identity on a deterministic real test vector.
for g in [False,True]:
 X=np.array([k for k in product(range(-3,4),repeat=3) if int(g)<=sum(t*t for t in k)<=9])
 K=9*np.dot(X,X.T)
 C=np.cos(X@np.array([.7,.96,1.6]))+1j*np.sin(X@np.array([.32,1.17,1.69]))
 C/=np.linalg.norm(C)
 D=np.diag(K)+1 if g else np.ones(len(X))
 if not g:K=np.ones_like(K)
 def key(a):return np.sum((np.sort(abs(a),axis=-1))*[49,7,1],axis=-1)
 T=X[:,None]+X
 R=key(T)
 b=np.zeros(343)
 i=np.unique(R) if g else np.unique(key(np.array(list(product(range(7),repeat=3)))))
 b[i]=np.loadtxt('grad.txt' if g else 'l4.txt')/1e5
 addr=T@[169,13,1]
 val=0;raw=0;maxi=0
 for d in np.unique(addr):
  p,q=np.where(addr==d)
  v=K[p,q]
  z=K[np.ix_(p,q)]
  ed=b[key(X[p,None]-X[q])]
  M=(1-b[R[p[0],q[0]]])*np.outer(v,v)+ed*z*z.T
  f=C[p]*C[q];raw+=abs(f@v)**2;val+=f.conj()@M@f
  w=np.sqrt(D[p]*D[q])
  maxi=max(maxi,np.linalg.eigvalsh(M/np.outer(w,w))[-1])
 print(g,len(np.unique(addr)),maxi,val,raw)
 assert abs(val-raw)<1e-8 and maxi<(12.2 if g else 45)
