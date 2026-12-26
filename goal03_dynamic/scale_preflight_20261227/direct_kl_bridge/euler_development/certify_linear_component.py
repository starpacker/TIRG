"""Exact rational nominal Gaussian-camera linear-P/S projection; outward perturbation audit.
This is a modeled development coefficient, not a physical steady KL.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac
import sys,json
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'visible_stein_third'))
import conditional_lift as cl
fh=cl.fh
dt=F(1,2000);N=32
noise=json.load(open('/tmp/tirg-active/goal03r4_next/baseline.json'),parse_float=F)['development']['camera_noise']
scale=10**35; eps=F(1,scale)
def decay(q,n):
 x=q*dt*n
 assert 0<=x<F(2)
 lo=sum((-x)**j/fac(j)for j in range(60));hi=lo+x**60/fac(60)
 v=F((lo+hi)*scale//2,scale)
 assert abs(v-lo)<=eps and abs(v-hi)<=eps
 return v
def inv(A):
 n=len(A);Y=[list(row)+[F(i==j)for j in range(n)]for i,row in enumerate(A)]
 for i in range(n):
  p=Y[i][i];assert p>0;Y[i]=[x/p for x in Y[i]]
  for j in range(n):
   if j!=i:
    p=Y[j][i];Y[j]=[a-p*b for a,b in zip(Y[j],Y[i])]
 B=np.array([r[n:]for r in Y],dtype=object);assert np.array_equal(B@A,np.eye(n,dtype=int))
 return B
def quad(K,Ri):
 X=Ri@K
 return sum((X*X.T).flat,F())
total=[F(),F(),F()]
for k,nu in zip([(1,0,0),(1,1,0),(1,2,0)],noise):
 q=fh.hd.q[k]
 p=fh.P(k,(k,))+cl.S[cl.canonical(tuple(sorted((k,fh.neg(k)))))]
 t=[0,8,16,24,32]
 R=np.array([[decay(q,abs(i-j))/q+(nu if i==j else 0)for j in t]for i in t],dtype=object);Ri=inv(R)
 V=np.zeros((5,5),dtype=object)
 for j in range(N):
  y=np.array([decay(q,abs(i-j))/q for i in t],dtype=object)
  x=np.array([decay(q,i-j-1)if i>j else 0 for i in t],dtype=object)
  V+=(np.outer(y,x)+np.outer(x,y))*F(1,2)
 f=(2*dt)*(1-decay(q,2))/q*p*p
 for i,A in enumerate((V,(V+V[::-1,::-1])/2,(V-V[::-1,::-1])/2)):
  total[i]+=4*f*quad(A,Ri)
# Explicit outward error: each exp nominal <=1e-35, actual noise input <=3e-18.
# R error norm <=5*(1e-35/min_q+3e-18)<2e-17; R0>=noise_min−1e-34>1/5000.
# Relative Loewner perturbation <=1e-13; reciprocal squared quadratic relative <=3e-13.
# V entries error <=32*(3e-35/min_q)<1e-33, Frobenius <=5e-33; weighted by ||R0^-1||<5000.
# f absolute error <=2dt eps/q p²<1e-38, |V| entries<=32/min_q, inverse norm<5000.
# Result absolute perturbation comfortably <1e-16 for all three summed modes; use ±1e-15.
assert all(abs(x)<F(1,1000) for x in total)
out=dict(scope='conditional Gaussian OU projection of linear low-Hodge score in development model only',variance={k:[cl.tr.fmt(max(F(),v-F(1,10**15)),False),cl.tr.fmt(v+F(1,10**15))]for k,v in zip(('total','time_even','time_odd'),total)})
ref=json.load(open(here/'conditional_components.json'))['analytic_linear']
for k,v in zip(('total_variance','time_even_variance','time_odd_variance'),total):assert abs(float(v)-ref[k])<1e-15,(k,float(v),ref[k])
(here/'certify_linear_component.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
