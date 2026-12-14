from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def calc(i,k):
 u,r,l,m,s=np.loadtxt(here/f'film{i}_{k}.txt',ndmin=2).T
 ix=np.argmin(abs(u-s))
 p=np.logaddexp(l,-l)-np.log(2)-m
 a=r-logsumexp(r)
 assert abs(np.exp(a).sum()-1)<1e-12
 return p[ix],logsumexp(a+p)
def K(x):return x*np.tanh(x/2)
v=np.array([[calc(i,k) for k in range(2)] for i in range(8)])
delta=v[:,0]-v[:,1]
print(np.column_stack([v[:,:,1],K(delta)]))
print('mean',K(delta).mean(0),'max',K(delta).max(0))
