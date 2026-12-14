from pathlib import Path
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import kron,eye,vstack,diags,csr_matrix
t,m=np.unique([9*sum(y*y for y in x) for x in product(range(-3,4),repeat=3) if 0<sum(y*y for y in x)<=9],return_counts=True)
v=1-np.exp(-t[:,None]*np.array([.003,.006,.009,.012,.015,.02,.025,.03,.04,.05,.06,.08,.1,.15]))
Q=np.column_stack([t,np.ones_like(t),v])
loss=np.column_stack([.0324*t*t,.0486*t,.0012*t[:,None]**2*(1-v/2)])
def solve(B,n):
 tau=np.linspace(0,1,n+1)**1.7*.052
 dt=np.diff(tau)
 nc=Q.shape[1]
 h=np.r_[dt,0]
 cost=(h[:,None]*(m@Q)).ravel()
 # terminal constant N paid linearly using upper chord
 cost[-nc+1]=10
 I=eye(n+1,format='csr')
 D=kron(diags(1/dt)@(I[1:]-I[:-1]),Q,format='csr')
 U=kron(I,Q,format='csr')
 H=kron(I,(1+t[:,None])*Q-loss,format='csr')
 bounds=[(B,B)]+[(0,0)]*(nc-1)+[(0,None)]*((n-1)*nc)+[(0,0),(0,4)]+[(0,0)]*(nc-2)
 A=[];b=[]
 z=(B*t*np.exp(-tau[:,None]*t)).ravel()
 for it in range(9):
  C=2*(diags(2*z)@U-H)
  for sl in [slice(None,-len(t)),slice(len(t),None)]:
   A.append(C[sl]-D)
   b.append(2*z[sl]**2-.0005)
  res=linprog(cost,vstack(A),np.concatenate(b),bounds=bounds,method='highs')
  if not res.success:print(res.message);return
  z=U@res.x
  err=np.max(2*(z*z-H@res.x)[:-len(t)]-D@res.x)
  err=max(err,np.max(2*(z*z-H@res.x)[len(t):]-D@res.x))
  print(B,it,res.fun,err,flush=True)
  if err<-.0001:
   np.savetxt(Path(__file__).with_name(f'curve{round(B*100)}.txt'),np.c_[tau,res.x.reshape(-1,nc)],fmt='%.13f')
   break
if __name__=='__main__':
 for B in (.4,.5,.6):solve(B,50)
 for i in range(8,37,4):solve(i/100,60)
