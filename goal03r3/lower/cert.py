"""Deterministic arithmetic on fixed static per-field bounds."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from mpmath import iv
import numpy as np
iv.dps=42
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
scale=(54,27,7)
probe=12
rho=F('.15')
risk=11
K=F('.00912')
assert (iv.sqrt(R('.008767'))+R('.00182'))**2<rr(K)
def entries(X):
 W=X[:,0,0]
 assert np.isfinite(X).all() and 0<W.min() and W.max()<4.49
 a=X[:,:,4]/scale
 b=(X[:,:,2]+abs(X[:,:,5]))/scale
 r=X[:,:,3]/np.square(scale)
 m=np.maximum(0.,(X[:,:,1]-X[:,:,2])/scale)
 assert np.all(a*a<=r+1.e-12) and np.all(m*m<=r+1.e-9)
 single=probe*m*m/(probe+r)
 f=probe/(probe+r.sum(axis=1))
 neg=(1/float(rho)-1)*f*(b*b).sum(axis=1)
 matrix=(a[:,:,None]*a[:,None,:]*(f*(1-float(rho)))[:,None,None]-neg[:,None,None]*np.eye(3))/(1+neg[:,None,None])
 return W[:,None]*single,W[:,None,None]*matrix

def bound(y,kind):
 eta,guard=[(F('.015'),F('.0001')),(F('.025'),F('.12')),(F('.02'),F('.48'))][kind]
 floor=(y*2**26).astype(np.float64)
 # Uniform guard subtracted before multiplying tests.
 vals=np.floor(floor).astype(np.int64)
 assert np.isfinite(y).all() and np.max(abs(y))<60
 unit=2**26
 n=len(vals)
 s=F(sum(map(int,vals)),unit)
 ss=F(sum(int(a)**2 for a in vals),unit*unit)
 e=F('1e-5')
 m=s-n*e
 v=ss-2*e*s+n*e*e
 assert (F(int(vals.min()),unit)-e)*eta>=-guard
 hot=(m-eta*v/(2*(1-guard))-risk/eta)/n
 return hot/(F('1.313') if hot>=0 else F('1.27615'))

def positive(d,b,f):
 x,y,z=[t-f for t in d]
 a,c,e=b
 return x>0 and x*y>a*a and (x*y*z+2*a*c*e-x*e*e-y*c*c-z*a*a)>0
def run(z):
 one,M=entries(z)
 singles=[bound(one[:,i],0)-probe*K for i in range(3)]
 d=[bound(M[:,i,i],1)-probe*K for i in range(3)]
 edges=[(bound(M[:,i,j],2),-bound(-M[:,i,j],2)) for i,j in [(0,1),(0,2),(1,2)]]
 assert all(a<=b for a,b in edges)
 lo,hi=-10000,10000
 while hi-lo>1:
  m=(hi+lo)//2
  if all(positive(d,p,F(m,10000)) for p in product(*edges)):lo=m
  else:hi=m
 print('sample normalized single',one.mean(0)/z[:,0,0].mean())
 print('sample normalized matrix',M.mean(0)/z[:,0,0].mean())
 print('individual square floors',*[float(x) for x in singles])
 print('diagonals',*[float(x) for x in d])
 print('off diagonals',[(float(a),float(b)) for a,b in edges])
 print('squared floor for all mixtures',lo/10000)
 for i,x in enumerate(singles):
  if x>0:print('individual norm floor in micro units',scale[i]*iv.sqrt(rr(x)))
 return singles,F(lo,10000),d,edges
if __name__=='__main__':
 data=np.load(Path(__file__).with_name('static.npz'))['base']
 assert data.shape==(24576,3,8)
 run(data)
