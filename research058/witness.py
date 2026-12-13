from pathlib import Path
import numpy as np
z=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')
q=np.array([10,19,46])
def obs(X,v):
 w=np.sqrt(q)*X
 d=1+q*v/2
 y=w/d
 return np.exp(2-(abs(w)**2/d).sum(-1)/2)*(y[...,0]*y[...,2]*y[...,1].conj()**2).real/(2*d.prod())
for X,v in [(z['y'],0),(z['films'],z['var'])]:
 f=obs(X,v)
 print('endpoints', (f[:,-1]-f[:,0])/2)
assert np.max(abs(obs(z['y'],0)))<=1
from math import factorial,exp,cosh
for i,(s,l) in enumerate(z['stats'][:,:2]):
 s*=.02;l*=.0002
 old=1.;cur=s
 v=1.;partial=[]
 for k in range(2,79):
  old,cur=cur,(s*cur-2*l*old)/k
  if k%2==0:v+=cur
  if k in [2,4,8,16,78]:partial.append(v)
 print(i,s,l,*partial)
 assert abs(v-exp(-l)*cosh(s))<1e-14
