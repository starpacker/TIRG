"""One-step odd transfer at a static passive field, no proposal draws."""
from itertools import product
from math import comb,prod
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
 os.environ[k]='1'
import numpy as np
import scipy.fft as ft
u=np.array([a for a in product(range(-3,4),repeat=3) if sum(x*x for x in a)<=9])
k=9*(u*u).sum(1)
q=1+k
n=len(k); h=.001; w=.002
d=24
shell=k==45
assert n==123 and shell.sum()==d and q.sum()==6495
def gaussian(rng,m):
 z=rng.standard_normal((m,123))
 z[:,61]*=np.sqrt(2.)
 return np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61],z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))/np.sqrt(2*(k+2))
def lookup():
 uu=(u[:,None,:]+u[None,:,:]).reshape(-1,3)
 pp,a=np.unique(uu,axis=0,return_inverse=True)
 kk=(q[:,None]+q[None,:]).ravel()/2
 nt=[np.bincount(a,weights=kk**j,minlength=len(pp)) for j in range(3)]
 nn=[]
 for pos in u:
  rows=pos-uu
  t=9*(rows*rows).sum(1)
  Q=(2*kk+(t+1))/3
  nn.append([np.sum(Q[t<=81]**j) for j in range(3)])
 return pp,np.array(nt),np.array(nn).T
pp,HH,JJ=lookup()
def evn(a,m):
 return sum(comb(m,i)*prod(range(1,i,2))*(n*w)**(i//2)*a**(m-i) for i in range(0,m+1,2))
def dot(A,B):return (A.conj()*B).real.sum(axis=-1)
def total(B,C,H):
 # Exact real variance; guard cancellation via actual implementation budget.
 return (abs(B)**2@H[0]+2*(B.conj()*C).real@H[1]+abs(C)**2@H[2])
def evaluate(X,size=20,level=45,debug=False):
 m=len(X)
 idx=(slice(None),*u.T);idx2=(slice(None),*pp.T)
 def spatial(A):
  z=np.zeros((m,size,size,size),complex)
  z[idx]=A
  return ft.ifftn(z,axes=(1,2,3),norm='forward').real
 def spec(x,allpairs=False):
  return ft.fftn(x,axes=(1,2,3),norm='forward')[idx2 if allpairs else idx]
 def avg(x):return x.mean(axis=(1,2,3))
 x=spatial(X)
 F=.01*(2*spec(x*spatial(k*X))-k*spec(x*x))
 f=spatial(F)
 Qf=spatial(q*F)
 G=q*X+spec(x*x*x)/6
 b=-h*G
 M=X+b
 delta=h*F
 # Two-node exact integration in drive amplitude for terms up to cubic in it.
 L0,L1,D,E=0.,0.,0.,0.
 for sign in [-1,1]:
  Y=M+sign*delta/np.sqrt(3.)
  y=spatial(Y);z=spatial(b+sign*delta/np.sqrt(3.))
  Qy=spatial(q*Y)
  L0+=.5*(avg(f*(x*z*z/(2*h)+z**3/(3*h)-.5*y*y*Qy)-Qf*y**3/6)-dot(q*q*F,Y))
  L1+=.5*(spec(f*(y*z/h-y*Qy)-Qf*y*y/2)-q*q*F-q*spec(f*y*y)/2)
  D+=.5*spec(f*((x/2+z)/h-Qy/2)-Qf*y/2,True)
  E-=.5*spec(f*y,True)
 T=F/(3*h)-q*F/6
 U=-F/2
 a=len(pp)//2
 assert np.all(pp[a]==0)
 L0+=w*(n*D[:,a].real+q.sum()*E[:,a].real)
 L1+=w*(3*n*T+2*q.sum()*U+n*q*U)
 B2=L0**2+w*dot(L1,L1)+2*w*w*total(D,E,HH)+6*w**3*total(T,U,JJ)
 upper=abs(spatial(M))+h*abs(f)
 fifth=np.sqrt(avg(f*f*np.sqrt(evn(upper,8)))*avg(np.sqrt(evn(upper,12))))/12
 weight=np.exp(dot(X,X)/2-avg(x*x*x*x)/24)
 def measure(level):
  P=k==level
  d=int(P.sum())
  A=2*dot(M[:,P],delta[:,P])/d
  A2=A**2+4*w*dot(delta[:,P],delta[:,P])/d**2
  C=(dot(M[:,P],M[:,P])-dot(X[:,P],X[:,P])+dot(delta[:,P],delta[:,P]))/d+w
  C2=C**2+4*w*dot(M[:,P],M[:,P])/d**2+2*w*w/d
  BC=L0*C+2*w*dot(L1[:,P],M[:,P])/d+2*w*w*(D[:,a].real+(1+level)*E[:,a].real)
  lead=abs(A+h*h*BC/4)
  cost=h*h*np.sqrt(C2)*(np.sqrt(B2)+2*fifth)/4
  if debug:return (F,G,L0,L1,D,E,T,U,BC,C,C2,B2)
  return np.column_stack([weight,1e6*lead,1e6*cost,1e12*A2,1e6*A,1e6*h*h*BC/4,1e6*h*h*np.sqrt(C2)*np.sqrt(B2)/4,1e6*h*h*np.sqrt(C2)*fifth/2])
 if level is None:return np.stack([measure(v) for v in (9,18,45)],axis=1)
 return measure(level)
def sample(seed,count,level=45,batch=32):
 rng=np.random.default_rng(seed)
 out=[]
 for i in range(0,count,batch):
  out.append(evaluate(gaussian(rng,min(count-i,batch)),level=level))
  if (i+batch)%4096==0:print('static fields',i+batch,flush=True)
 return np.concatenate(out)
def pilot():
 from time import perf_counter
 t=perf_counter()
 array=sample(32383,1024,None)
 for level,a in zip((9,18,45),array.transpose(1,0,2)):
  W,L,B,U=a[:,:4].T
  avg=lambda v:W@v/W.sum()
  T=np.maximum(0,L-B)
  print('level, data, sec',level,np.round(W@a/W.sum(),6),round(perf_counter()-t,3))
  print('amplitude, rejection, norm, cost',avg(T*T)**.5,.0955*(avg(T*T*U)/avg(T*T))**.5,avg(L*L)**.5,avg(B))
if __name__=='__main__':pilot()
