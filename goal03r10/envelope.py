"""Conditional resolvent at fixed field. First-order loss only in the x derivative of high modes."""
from conditional import *
from scipy.linalg import eigh
from scipy.special import eval_hermitenorm
from math import factorial
def potential(G,t,x,c):
 M=at(G,x)
 z=r*r*x*x/4-r/2
 p=1/np.sqrt(t[1:])
 J=sparse.diags(p)
 W=J@(-M[1:,1:]+sparse.eye(len(p))*(z-c))@J
 v=p*M[1:,0].toarray().ravel()
 ans,info=cg(W,v,rtol=1e-10,maxiter=100)
 assert not info
 return M[0,0]-z+v@ans
def costs(k,c):
 G,t,d=form(k)
 x=np.linspace(-6,6,121)
 U=np.array([potential(G,t,x0,c) for x0 in x])
 print('k,c',k,c,'maximum',U.max(),'curve',U[40:101:5],flush=True)
 grid=np.linspace(-6,6,601)
 from scipy.interpolate import CubicSpline
 u=CubicSpline(x,U)(grid)
 h=grid[1]-grid[0]
 basis=np.array([np.exp(-r*grid**2/4)*(r/(2*np.pi))**.25, np.sqrt(r)*grid*np.exp(-r*grid**2/4)*(r/(2*np.pi))**.25])
 mat=np.diag(u-2/h**2)+np.diag(np.ones(len(u)-1),1)/h**2+np.diag(np.ones(len(u)-1),-1)/h**2
 for degree in (7,8):
  row=basis[0]*eval_hermitenorm(degree,np.sqrt(r)*grid)/np.sqrt(factorial(degree))
  mat+=c*h*np.outer(row,row)
 for j in (0,1,2):
  A=mat-100*h*(basis[:j].T@basis[:j])
  print(j,'low penalty eigenvalues',eigh(A,subset_by_index=[len(u)-4,len(u)-1],eigvals_only=True),flush=True)
 np.savez(here10/f'curve{k}.npz',x=x,U=U,c=c)
if __name__=='__main__':
 for k in (3,4,5):costs(k,1.)
