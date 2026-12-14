from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
X=np.load(here.parent/'out/steady/anchor.npz')['y']
def obs(i,j):
 w=np.sqrt([10,19,46])*X[:,[i,i,j],[0,1,2]]
 return np.exp(2-(abs(w)**2).sum(-1)/2)*(w[:,0]*w[:,2]*w[:,1].conj()**2).real/2
f=(obs(4,0)-obs(0,4))/2
assert abs(f).max()<=1
def density(a):
 u,r,l,m,v=a.T
 return logsumexp(r+np.logaddexp(l,-l)-np.log(2)-m)-logsumexp(r)
def value(i):
 with np.load(here/f'film{i}.npz') as file:
  a=file['a']
  h=np.array([density(file[f'b{j}']) if np.isfinite(a[j,1]) else density(a) for j in range(len(a))])
  flip=int(file['orientation'])
 r=a[:,1]
 w=np.exp(r-logsumexp(r))
 t=(1-2*flip)*(density(a)-h)
 assert np.max(abs(t))<28
 score=np.tanh(t/2)
 k=t*score
 u=f[i]*1e-5
 g=2*np.arctanh(u)
 lo=u*g+(g+2*u/(1-u*u))*(score-u)
 assert np.min(k-lo)>-1e-14
 return [i,flip,w@score,w@lo,w@k,w@(k-lo),k.max()]
v=np.array([value(i) for i in range(8)])
np.set_printoptions(precision=10)
print(v)
print('mean',v.mean(0))
