from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def split(i,k):
 a=np.loadtxt(here/f'split{i}_{k}.txt')
 assert np.allclose(a[:,:5],np.loadtxt(here/f'film{i}_{k}.txt'),atol=1e-10,rtol=0)
 s,r,l,m,v,h=a.T
 assert np.max(abs(r-r[0]))<np.log(2)
 alpha=h[1:3]-h[0]
 beta=r[1:3]-r[0]-alpha+v[1:3]
 def lc(x):return np.logaddexp(*x)-np.log(2)
 return np.array([lc(alpha),lc(beta),lc(alpha+beta)-lc(alpha)-lc(beta),lc(alpha+beta)])
v=np.array([split(i,0)-split(i,1) for i in range(8)])
print(v)
print('rms',np.mean(v*v,axis=0)**.5)
