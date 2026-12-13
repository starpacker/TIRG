exec(open("geom.py").read().split("for a in")[0])
L=np.vstack(([0,0,0],K))
from scipy.spatial.distance import cdist
i,j,k=np.where(np.sum((K[:,None,None]+K[None,:,None]-L)**2,3)==0)
def norm(u):return u/np.linalg.norm(u)
def piece(a):
 w=2*a*(1+t)-a*a
 T=abs((K[i]*K[j]).sum(1))/np.sqrt(w[i]*t[j])
 A=B=norm(np.ones(len(K)))
 for _ in range(80):
  C=norm(np.bincount(k,T*A[i]*B[j]))
  A=norm(np.bincount(i,T*C[k]*B[j]))
  B=norm(np.bincount(j,T*C[k]*A[i]))
 print(a,(T@(A[i]*B[j]*C[k]))**2,(T*C[k]/A[i]/B[j]).max())
for a in [10,12,14,16]:piece(a)
