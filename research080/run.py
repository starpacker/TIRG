from pathlib import Path
import numpy as np,runpy
from itertools import product
from collections import Counter
root=Path(__file__).resolve().parents[1]
z=runpy.run_path(str(root/'research020/reflect.py'))
from parity_reference import mix_front,dot,d
from posterior_smoothing import N
K=[k for k in product(range(-3,4),repeat=3) if sum(t*t for t in k)<=9]
Q=np.array([1+9*sum(t*t for t in k) for k in K])
pairs=Counter(tuple(a+b for a,b in zip(i,j)) for i in K for j in K)
mult=np.array([sum(pairs[tuple(a-b for a,b in zip(k,i))] for i in K) for k in K])
print('triple range',mult.min(),mult.max())
conj=np.array(K)[:,2]<0
ix=tuple(np.where(conj[:,None],-np.array(K),np.array(K)).T)
def full(X):
 x=X[(slice(None),*ix)]
 return np.where(conj,x.conj(),x)
grid=np.indices((13,)*3).reshape(3,-1)/13
H=np.exp((2j*np.pi)*(np.array(K)@grid))
def proj(x):return x@H.conj().T/H.shape[1]
out=[]
for l,(X,Z,U,film,S) in enumerate(z['paths']):
 for j in range(64):
  b,f,h=mix_front(X)
  x=full(X)
  u=(x@H).real
  G=x*Q+proj(u**3/6)
  assert abs(G+full(b)).max()<1e-9
  w=G*Q+proj(u**2*(G@H).real/2)-123*x
  norm=np.linalg.norm(w,axis=1)
  err=np.sqrt((abs(x)**2)@mult)/2
  for k in range(3):
   c=K.index((1,k,0))
   m=(norm+2*abs(w[:,c])**2/norm)/(2*np.sqrt(np.pi))
   m0=norm/(2*np.sqrt(np.pi))
   for i in range(4):out.append([4*l+i,j,k,norm[i],err[i],m0[i]-err[i],m[i]+err[i],Q[c]+np.mean(u[i]**2)/2])
  e=np.sqrt(2*d)*Z[j]
  y=X+d*b+e
  by,_,hy=mix_front(y)
  back=X-y-d*by
  take=U[j]<np.minimum(0,h-hy+(dot(e,e)-dot(back,back))/(4*d))
  X=np.where(take[:,None,None,None],y,X)
out=np.array(out)
np.savetxt(root/'research080/raw.txt',out)
print('min lower max upper max relative radius',out[:,5].min(),out[:,6].max(),(out[:,4]/(out[:,4]+out[:,5])).max())
print('at h=.001',out[:,5].min()*d**1.5,out[:,6].max()*d**1.5)


for k in range(3):
 a=out[out[:,2]==k];print(k,np.min(d*a[:,7]-d**1.5*a[:,6]),np.max(d*a[:,7]-d**1.5*a[:,5]))
