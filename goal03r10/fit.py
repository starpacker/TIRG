from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
r=2.670105867352688
here10=Path(__file__).resolve().parent
d=np.load(here10/'curve5.npz')
x=d['x'];u=d['U']
N=40
X=np.diag(np.sqrt(np.arange(1,N+4)/r),1)
X=X+X.T
K=np.array([np.linalg.matrix_power(X,j)[:N,:N] for j in range(5)])
A=-r*np.diag(np.arange(N).astype(float))+r*r/4*K[2]-r/2*K[0]
A[0,0]-=100;A[1,1]-=100;A[7,7]+=1;A[8,8]+=1
G=x[:,None]**np.arange(5)
def score(v):
 a,z=eigh(A+np.einsum('i,ijk->jk',v,K),subset_by_index=[N-1,N-1])
 return a[0],np.einsum('i,kij,j->k',z[:,0],K,z[:,0])
if __name__=='__main__':
 for cubic in [False,True]:
  bounds=[(None,None)]*3+[(None,None) if cubic else (0,0),(-.22,-.0001)]
  res=minimize(score,[2,3,-1,0,-.07],method='SLSQP',jac=True,bounds=bounds,constraints=[dict(type='ineq',fun=lambda v:G@v-u,jac=lambda v:G)],options=dict(ftol=1e-11))
  p=res.x
  print(cubic,res.success,res.fun,p)
  print(x[(G@p-u)<.002])
