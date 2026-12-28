"""Deterministic first-order proposal residual r for 3 frozen charged legs.
Exact Gaussian polynomial norms plus actual cubic mean perturbation bound.
No new acquisitions, no claim full K error.
"""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product
from math import factorial,comb,nextafter,inf
from pathlib import Path
from mpmath import iv
import json
from mh_augmented_direction_covariance import W,K,ix
iv.dps=50;N=123;h=F(1,1000);a0=F(7,10);s=[1/(F(int(k))+F(9,5))for k in K];vr=s+[2*h]*N
Q=[F(int(k)+1)for k in K];d0=[1-h*q for q in Q];D=[1-h*(q+a0)for q in Q]
modes=[tuple(map(int,w))for w in W];idx={k:i for i,k in enumerate(modes)}
def I(x):
 x=F(x);return iv.mpf(x.numerator)/iv.mpf(x.denominator)
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
def zeros():return defaultdict(lambda:I(0))
def add(t,q):return tuple(p+r for p,r in zip(t,q))
def sub(t,q):return tuple(p-r for p,r in zip(t,q))
def rev(i):return i//N*N+122-i%N
def addraw(A,t,c):A[tuple(sorted(t))]+=c
# r_i=.7 x_i-Π(x^3)_i/6
def rpoly(k):
 R=defaultdict(F);R[(k,)]=a0
 for p in range(N):
  for q in range(N):
   j=idx.get(sub(sub(modes[k],modes[p]),modes[q]))
   if j is not None:addraw(R,(p,q,j),-F(1,6))
 return R
def rp(p,q):
 A=defaultdict(F)
 for t,c in rpoly(q).items():addraw(A,(p,)+t,c*D[p])
 for t,c in rpoly(p).items():addraw(A,(q,)+t,c*D[q])
 return A
def substitute(A):
 B=defaultdict(F)
 for t,c in A.items():
  for flags in product((False,True),repeat=len(t)):
   v=c;key=[]
   for i,f in zip(t,flags):
    v*=1 if f else d0[i];key.append(i+N if f else i)
   addraw(B,key,v)
 return {t:c for t,c in B.items()if c}
def wick(A):
 B=defaultdict(F)
 def rec(t,left,c):
  if not t:addraw(B,left,c);return
  x=t[0];rec(t[1:],left+(x,),c)
  for j,y in enumerate(t[1:]):
   if rev(x)==y:rec(t[1:j+1]+t[j+2:],left,c*vr[x])
 for t,c in A.items():
  if c:rec(t,(),c)
 return {t:c for t,c in B.items()if c}
def norms(A):
 B=defaultdict(F)
 for t,c in wick(A).items():
  nrm=c*c
  for i in t:nrm*=vr[i]
  for j in Counter(t).values():nrm*=factorial(j)
  d=sum(i<N for i in t);B[d,len(t)-d]+=nrm
 return B
# exact flattening tensor substituting actual mean e=-hΠx³/6 for one noise.
R={(0,0,0):F(1)};cs=[R];cov={p:v for p,v in zip(modes,s)}
for k in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in cov.items():C[add(p,q)]+=v*w
 cs.append(C)
Op={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=(I(h*sum(s)/2)if g==1 else I(h/6))/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if sub(p,q)in idx),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def shift(P):
 Z=zeros()
 for (d,H),nrm in P.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    fac=I(H*factorial(r)*comb(d,r)*comb(g,r))*iv.sqrt(I(F(factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    Z[j,H-1]+=nrm*Op[g,r]*fac
 return Z
def fourth(deg):
 Z=zeros()
 for d,v in deg.items():
  for e,w in deg.items():
   for r in range(min(d,e)+1):
    j=d+e-2*r;c=I(factorial(r)*comb(d,r)*comb(e,r))*iv.sqrt(I(F(factorial(j),factorial(d)*factorial(e))))
    Z[j]+=c*iv.sqrt(v*w)
 return iv.sqrt(iv.sqrt(sum((v*v for v in Z.values()),I(0))))
cap=iv.exp(I(F(24,25)))/I('0.9037998246297136')
def calc(A):
 src=norms(A);ref=substitute(A);dif=dict(ref)
 for t,c in A.items():dif[t]=dif.get(t,F(0))-c
 diff=norms(dif);D1={k:iv.sqrt(I(v))for k,v in diff.items()}
 y={k:iv.sqrt(I(v))for k,v in norms(ref).items()}
 Z=zeros();Z.update(D1);shifts=[]
 for j in range(1,max(len(t)for t in A)+1):
  y={k:v/I(j)for k,v in shift(y).items()}
  shifts.append(up(iv.sqrt(sum((v*v for v in y.values()),I(0)))))
  for k,v in y.items():Z[k]+=v
 norm=iv.sqrt(sum((v*v for v in Z.values()),I(0)))
 srcdeg=defaultdict(F)
 for (d,H),v in src.items():assert H==0;srcdeg[d]+=v
 src2=iv.sqrt(I(sum(src.values())));src4=fourth({k:I(v)for k,v in srcdeg.items()})
 sqrtD=I(h)*iv.sqrt(cap/I(2))*norm
 return dict(source_L2_gaussian=up(src2),source_L4_gaussian=up(src4),actual_mu_det_L2=up(I(h)*iv.sqrt(cap)*src2),actual_mu_det_L4=up(I(h)*iv.sqrt(iv.sqrt(cap))*src4),reference_difference_gauss_L2=up(iv.sqrt(I(sum(diff.values())))),shift_Taylor_bounds=shifts,actual_difference_gauss_L2=up(norm),actual_sqrt_Dirichlet_det=up(sqrtD),actual_Dirichlet_det=up(sqrtD**2))
cam=[idx[(1,0,0)],idx[(1,1,0)],idx[(-2,-1,0)]]
out=[]
for l,r in enumerate(cam):
 p,q=cam[(l+1)%3],cam[(l+2)%3]
 row=dict(leg=l,a=calc(rp(p,q)),b=calc(rpoly(r)));out.append(row);print(row,flush=True)
res=dict(scope='actual MH accepted-edge Dirichlet upper of deterministic first-order e_det=h r only; excludes rejection residual, e_a quadratic correction, J and full propagation',w_over_gauss_density_cap=up(cap),rows=out)
Path('MH_WEAK_B_FOURSTEP_DETERMINISTIC_DIRICHLET.json').write_text(json.dumps(res,indent=2)+'\n')
