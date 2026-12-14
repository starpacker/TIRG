from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def K(z):return z*np.tanh(z/2)
def lc(z):return np.logaddexp(z,-z)-np.log(2.)
def calc(i):
 R,L,M,T,B=np.loadtxt(here/f'film{i}.txt').T
 p=lc(L)-M;q=lc(T)-B
 w=R+np.logaddexp(p,q)
 w=np.exp(w-logsumexp(w))
 def f(idx):
  a=logsumexp((R+p)[idx],1);b=logsumexp((R+q)[idx],1)
  nz=np.isfinite(a)
  return w[idx].sum(1)[nz]@K(a[nz]-b[nz])
 a=np.arange(len(R))
 k=[f(a.reshape(-1,m)) for m in [1,2,4,8,48]]
 assert np.max(np.diff(k))<1e-12
 return [1/(w@w),*k]
v=np.array([calc(i) for i in range(8)])
np.set_printoptions(precision=10)
print(v)
print('mean',v.mean(0))
print('ratio',v[:,-1].sum()/v[:,1].sum())
