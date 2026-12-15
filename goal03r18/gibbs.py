"""Frozen 2^20 iid auxiliary Gaussians. No time transitions."""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from fast import sample
base=Path(__file__).resolve().parent
N=2**20
def data():
 seed=int((base/'seed.txt').read_text('ascii').strip(),16)
 rng=np.random.default_rng(seed)
 y=np.empty((N,3))
 for j in range(0,N,128):
  y[j:j+128]=sample(rng,128)
  if (j+128)%65536==0:print('progress',j+128,flush=True)
 p=base/'gibbs.npy'
 if p.exists():np.testing.assert_allclose(np.load(p),y,rtol=1e-8,atol=1e-12)
 else:np.save(p,y)
def price(y):
 assert y.shape==(N,3) and np.isfinite(y).all()
 w,b,f=y.T
 assert (w>0).all() and w.max()<4.49
 def event(x,m2,t,name):
  # 1+x+x²/2 >= exp(x−x²/2). Each given direction charges exp(−9).
  loss=t*(np.mean(x*x)+m2)/2+9/(N*t)
  bound=x.mean()-loss
  print(name,'empirical, empirical second, allowance, lower',x.mean(),np.mean(x*x),loss,bound)
  return bound
 # E(w²)<=20.1, Ew²f²<=20.1*.00001975, fourth bounds for f,b
 z=event(w,20.1,.0008,'Z')-1e-6
 upper=-event(-w,20.1,.0008,'-Z')+1e-6
 m=event(w*f,.000397,.20,'mean')-1e-9
 odd=-event(-w*b*b,2.56e-7,8.,'odd')+1e-11
 even=-event(-w*f*f,5.43e-8,17.,'even')+1e-11
 assert z>0 and m>0 and odd>0 and even>0
 lo=m/upper
 so,se=np.sqrt(odd/z),np.sqrt(even/z-lo*lo)
 print('Gibbs: lower active, upper odd RMS, upper even sd',lo,so,se)
 return lo,so,se
if __name__=='__main__':
 if '--redo' in sys.argv:data()
 price(np.load(base/'gibbs.npy'))
