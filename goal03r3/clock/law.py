"""Calendar clock input from the saved 053/132 static Gibbs sample."""
from pathlib import Path
import numpy as np
from math import isqrt
from fractions import Fraction as F
import sys,json,csv
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'research053'))
import replay
N=393216
def rebuild():
 T=np.load(root/'research132/raw.npz')['T']
 r=[]
 q=np.r_[1,np.repeat(1+9*np.sum(replay.m**2,axis=1),2)]
 for j in range(96):
  with np.load(root/'research053'/('block%03d.npz'%j)) as d:
   replay.g.bit_generator.state=json.loads(d['before'].item())[0]
   z=replay.g.standard_normal((int(d['total']),123))[d['ids']]
   r.extend((z**2)@(q/(q+.55)))
 assert len(r)==len(T)==N
 X=.0000064*(np.array(r)*T)**2
 # Uniform numerical guard in units of normalized action 64 A
 U=np.ceil(X*10**10).astype(np.int64)+100
 print('upper sample mean',U.mean()/1e10)
 assert sum(map(int,U))<=F('.110118')*N*10**10
 # Bernstein for the lower deviation from the mean
 d=F('.00034')
 assert N*d*d>42*(64**2*F('2.413e-7')+F('.113344')*d/3)
 assert d+F('.110118')<F('.11046')
 # simultaneous via the entire set of ranks 0..N-1.
 U.sort()
 pth=here/'counts.csv'
 lines=''.join(f'{k},{N-int(np.searchsorted(U,k*10**6,side="right"))}\n' for k in range(1600,3401))
 if pth.exists():assert pth.read_text()==lines
 else:pth.write_text(lines,encoding='ascii')
from functools import lru_cache
@lru_cache(None)
def p(k):
 # upper bound for the tail at any point having k exceedances
 d=21
 den=10**9
 r=F(isqrt((d*d+2*k*d)*den**2)+1,den)
 z=F(k+d+r,N)
 assert (z*N-k)**2>2*d*z*N
 if z>=1:return F(1)
 # Tighten by Poisson Chernoff. Floating quantile is only a candidate.
 from mpmath import iv
 # Direct lower-tail Chernoff root proposed by bisection.
 import math
 lo=k;hi=float(z*N)
 for j in range(40):
  a=(lo+hi)/2
  if a-k-(k*math.log(a/k) if k else 0)>21:hi=a
  else:lo=a
 root=F(int(hi*10**6)+2,10**6)
 y=iv.mpf(root.numerator)/root.denominator
 assert y>k and y-k-(k*iv.log(y/k) if k else 0)>21
 return min(z,root/N)
if __name__=='__main__':rebuild()
