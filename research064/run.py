from pathlib import Path
import numpy as np,runpy
here=Path(__file__).resolve().parent
root=here.parent
z=runpy.run_path(str(root/'research020/reflect.py'))
from parity_reference import mix_front,dot,d
from posterior_smoothing import N
anchor=np.load(root/'out/steady/anchor.npz')
from itertools import product
phase=np.exp(2j*np.pi*np.array(list(product(range(2),range(4),range(2))))/[2,4,2])
def orbit(X):
 y=np.repeat(X,len(phase),0)
 for j in range(3):
  y[:,1,j,0]*=np.tile(phase[:,j],len(X))
  y[:,-1,-j,0]=y[:,1,j,0].conj()
 return y
def obs(X):
 q=np.array([10,19,46])
 r=1+q*anchor['var']/2
 def one(i,j):
  w=np.sqrt(q)*X[:,[i,i,j],[0,1,2]]
  v=w/r
  return np.exp(2-(abs(w)**2/r).sum(1)/2)*(v[:,0]*v[:,2]*v[:,1].conj()**2).real/(2*r.prod())
 return (one(4,0)-one(0,4))/2
data=[]
for k,(X,Z,U,film,S) in enumerate(z['paths']):
 R=0;rev=0
 L=M=T=B=0
 for j in range(N):
  b,F,H=mix_front(X)
  y=X+d*b+np.sqrt(2*d)*Z[j]
  f,F,H=mix_front(orbit(X))
  g,G,J=mix_front(orbit(y))
  eta=orbit(y)-orbit(X)-d*f
  back=orbit(X)-orbit(y)-d*g
  l=-dot(eta,eta)/(4*d)
  m=-dot(back,back)/(4*d)
  A=H-J+m-l
  acc=U[j]<np.minimum(0,A[::16])
  yes=np.repeat(acc,16)
  with np.errstate(divide='ignore'):
   flag=np.where(yes,np.minimum(0,A),np.log(-np.expm1(np.minimum(0,A))))
   flip=np.where(yes,np.minimum(0,-A),flag)
  if j==0:R=-H
  R=R+l+flag
  rev=rev+np.where(yes,m,l)+flip
  if j<64:
   L=L+.01*dot(eta,F)
   M=M+1e-7*dot(F,F)
  if j>=48:
   T=T+.01*np.where(yes,dot(back,G),dot(eta,F))
   B=B+1e-7*np.where(yes,dot(G,G),dot(F,F))
  X=np.where(acc[:,None,None,None],y,X)
 rev-=np.where(yes,J,H)
 assert np.max(abs(rev[np.isfinite(R)]-R[np.isfinite(R)]))<1e-9
 a=np.stack([R,rev,L,M,T,B],1).reshape(4,16,6)
 assert np.max(abs(a[:,0,2:]-anchor['stats'][4*k:4*k+4]*[.02,.0002,.02,.0002]))<1e-10
 data.extend(a)
v=np.array(data)
np.savez(here/'weights.npz',data=v,obs=obs(anchor['films']),phase=phase)
