from pathlib import Path
from scipy.special import logsumexp
import numpy as np
root=Path(__file__).parent
a=np.stack([np.load(root/f'log{i}.npy') for i in range(256)]).reshape(8,16,2,2,4)
def score(z):
 p=logsumexp(z[...,:2],axis=(1,2,4))
 q=logsumexp(z[...,2:],axis=(1,2,4))
 return np.tanh((p-q)/2)
for n in [1,2,4,8,16]:
 for k in [1,2]:
  y=score(a[:,:n,:k])
  print(n,k,np.mean(y[:,1]**2)**.5,abs(y[:,0]-y[:,1]).max())
print(score(a))
print('finite',np.isfinite(a).all(axis=(3,4)).sum((1,2)))
