"""Dissipation pilot, auxiliary Gaussian only."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
 os.environ[key]='1'
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'goal03r16'))
from fast import *
from scipy.linalg import eigvalsh

def mat(z,beta=.005):
 t=1/(4*(1/6-beta))
 zz=(convolve@np.outer(z,z).ravel())[D]
 return np.diag(1+k-t*.0001*k*k)+(.005*t*sumK-.02*Kdiff)*mult(z)+(.5-.25*t)*zz

def ev(z):
 return eigvalsh(mat(z)/np.sqrt(q[:,None]*q[None,:]),subset_by_index=[0,0])[0]

b=.005
t0=1/(4*(1/6-b))
a0=.5-.25*t0
l0=.005*t0/a0
k0=.0001*t0+a0*l0**2
def dshift(d,m=2):
 return .02*d*(np.where(k==0,m,0)+(1.529+1/m)*k)
def base(z):
 return np.diag(1+k-k0*k*k)-.02*Kdiff*mult(z)
def floor(b=.85):
 return np.maximum(0*k,.2*q+dshift(6)),.5*q-b+dshift(3)
def center(z,b=.85):
 A=base(z)
 return min(eigvalsh(A-np.diag(x),subset_by_index=[0,0],check_finite=False)[0] for x in floor(b))
def ok(z,b=.85,guard=1e-5):
 A=base(z)
 try:
  for x in floor(b):
   cho_factor(A-np.diag(x+guard),check_finite=False)
  return True
 except np.linalg.LinAlgError:
  return False
if __name__=='__main__':
 rng=np.random.default_rng(7218712)
 out=[]
 for _ in range(640):
  z=gsample(rng)
  out.append((center(z,.75),center(z,.8),center(z)))
 a=np.array(out)
 print('pilot minimum, q=.01 and failures at .75,.80,.85',a.min(0),np.quantile(a,.01,axis=0),(a<1.e-5).sum(0))
