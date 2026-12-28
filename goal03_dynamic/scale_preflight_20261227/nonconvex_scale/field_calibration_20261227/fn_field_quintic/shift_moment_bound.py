"""Strict W_l weighted true-y-shift quintic majorant using spatial operator.
This intentionally bounds |E(r)| by h/6 sqrt(Nmode * avg X^6), and
E[Q² (avg X^6)^p] by explicit Gaussian Wick tensor multiplication operator.
No simulator. W_t-W_l cross requires separate bound.
"""
from pathlib import Path
import sys,json,itertools,math
from collections import defaultdict
from fractions import Fraction as F
from math import factorial,comb
import numpy as np
from mpmath import iv
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_augmented_direction_covariance import W,K,Q
iv.dps=45
s=[1/(F(int(k))+F(18,10))for k in K];vx=sum(s);h=F(1,1000);v=2*h*len(K);cap=h*h*len(K)/36
spec={tuple(int(x)%13 for x in k):si for k,si in zip(W,s)};D={(0,0,0):F(1)};lam=[F(1)]
for r in range(1,4):
 n=defaultdict(F)
 for p,c in D.items():
  for q,z in spec.items():n[tuple((a+b)%13 for a,b in zip(p,q))]+=c*z
 D=n;lam.append(max(D.values()))
def I(f):return iv.mpf(f.numerator)/f.denominator
cache={}
def K2(m):
 if m in cache:return cache[m]
 # fixed parity input polynomial: all d congruent to m modulo2.
 ds=list(range(m%2,m+1,2));outs=list(range(1-m%2,m+4,2));T=[[iv.mpf(0)for d in ds]for j in outs]
 for jd,d in enumerate(ds):
  for k,w in ((3,F(1)),(1,3*vx)):
   for r in range(min(k,d)+1):
    a,b=k-r,d-r
    c=F(factorial(r)*comb(k,r)*comb(d,r))*w
    z=c*c*F(factorial(a)*factorial(b),factorial(d))*sum((comb(a,j)*comb(b,j)*vx**(a-j)*lam[r+j]for j in range(min(a,b)+1)),F(0))
    T[outs.index(d+k-2*r)][jd]+=iv.sqrt(I(z))
 # Nonnegative majorant matrix exact rational upper entries; verified
 # positive test vector and Collatz ratio bound on spectral radius of T^T T.
 U=[[F.from_float(math.nextafter(float(t.b),math.inf))for t in row]for row in T]
 G=[[sum((row[i]*row[j]for row in U),F(0))for j in range(len(ds))]for i in range(len(ds))]
 Gf=np.array([[float(x)for x in q]for q in G]);e,u=np.linalg.eigh(Gf);vec=[F.from_float(max(1e-6,abs(float(x))))for x in u[:,-1]]
 upper=max(sum((z*a for z,a in zip(row,vec)),F(0))/b for row,b in zip(G,vec))
 cache[m]=upper
 return upper
def pm(A,B):
 D=defaultdict(F)
 for (a,b,c),v in A.items():
  for (i,j,k),z in B.items():D[a+i,b+j,c+k]+=v*z
 return dict(D)
def plus(*xs):
 D=defaultdict(F)
 for X in xs:
  for k,v in X.items():D[k]+=v
 return dict(D)
def scale(A,v):return {k:v*z for k,z in A.items()}
# U=M(0)^2, V=M(lag)^2, L² <= cap * R with R=avg X^6.
delta=F(1,10);L={(0,0,1):cap};one={(0,0,0):F(1)};U={(1,0,0):F(1)};V={(0,1,0):F(1)}
Ad=pm(L,plus(scale(U,4*(1+delta)),scale(L,1+1/delta),scale(one,12*v)))
T=plus(scale(V,1+delta),scale(L,1+1/delta))
Bt=plus(pm(pm(T,T),T),scale(pm(T,T),33*v),scale(T,225*v*v),scale(one,189*v**3))
Al=plus(pm(U,U),scale(U,14*v),scale(one,19*v*v))
S=plus(scale(V,3+F(3,2)*delta),scale(L,1+F(3,2)/delta),scale(one,3*v))
Bd=pm(L,plus(pm(S,S),scale(plus(scale(V,4*(1+delta)),scale(L,1+1/delta)),27*v),scale(one,162*v*v)))
base=json.loads((Path(__file__).parent/'QUINTIC_SHIFT_BASE.json').read_text())['base_weighted_monomial_bounds']
out={}
for name,poly in [('Ad_Bt',pm(Ad,Bt)),('Al_Bd',pm(Al,Bd))]:
 total=F(0);parts=[]
 for (a,b,p),c in sorted(poly.items()):
  # Q = W_l F M(0)^a M(lag)^b has degree 5+a+b and known parity;
  # for every spatial integration, multiply by X(r)^3 precisely.
  m=5+a+b;fac=F(1)
  for j in range(p):fac*=K2(m+3*j)
  q=F.from_float(base[f'{2*a},{2*b}'][1]);z=c*q*fac;total+=z
  parts.append(dict(a=a,b=b,p=p,contribution=float(z)))
 z=I(total)*(I(h)/24)**2
 out[name]=dict(L2_upper=math.nextafter(float(iv.sqrt(z).b),math.inf),variance_upper=math.nextafter(float(z.b),math.inf),parts=parts)
print({k:v['L2_upper']for k,v in out.items()},flush=True)
result=dict(scope='W_l only actual y-shift quintic: spatial projected drift sup bound + rigorous Gaussian tensor operator; no physical acquisition',lambda_r=[float(a)for a in lam],operator_K2={m:float(x)for m,x in cache.items()},rows=out)
(Path(__file__).parent/'SHIFT_MOMENT_BOUND.json').write_text(json.dumps(result,indent=2)+'\n')
