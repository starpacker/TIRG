"""Strict actual accepted score L4 and deterministic-only quadratic wedge subterm.
No gate/dual residual/full Q certification."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
from collections import defaultdict,Counter
from itertools import product
from math import factorial,comb,nextafter,inf
from mh_weak_B_prep_signed_stein_exact_export import exact_H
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


from mh_weak_B_four_step_charged import rots,Cams
from collections import defaultdict
vr=s+[h]*N+[h]*N
# common mean η=(ηY+ηZ)/2, independent difference ξ=(ηY−ηZ)/2, each covariance h.
# shift acts only on common η, so multiply previous normalized shift by sqrt(2).
def norm3(A):
 B=defaultdict(F)
 def rec(t,left,c):
  if not t:addraw(B,left,c);return
  x=t[0];rec(t[1:],left+(x,),c)
  for j,y in enumerate(t[1:]):
   if rev(x)==y:rec(t[1:j+1]+t[j+2:],left,c*vr[x])
 for t,c in A.items():
  if c:rec(t,(),c)
 Z=defaultdict(F)
 for t,c in B.items():
  nrm=c*c
  for i in t:nrm*=vr[i]
  for j in Counter(t).values():nrm*=factorial(j)
  key=tuple(sum(i//N==g for i in t)for g in range(3));Z[key]+=nrm
 return {k:iv.sqrt(I(v))for k,v in Z.items()}
def merge(A,B):
 R=zeros();R.update(A)
 for k,v in B.items():R[k]+=v
 return R
def shift3(P):
 Z=zeros()
 for (d,H,W),nrm in P.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    fac=I(H*factorial(r)*comb(d,r)*comb(g,r))*iv.sqrt(I(F(2*factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    Z[j,H-1,W]+=nrm*Op[g,r]*fac
 return Z
def L2(A):return iv.sqrt(sum((v*v for v in A.values()),I(0)))
def L4(A):
 Z=zeros()
 for k,v in A.items():
  for t,w in A.items():
   for rs in product(*(range(min(d,e)+1)for d,e in zip(k,t))):
    j=tuple(d+e-2*r for d,e,r in zip(k,t,rs));c=I(__import__('math').prod(factorial(r)*comb(d,r)*comb(e,r)for d,e,r in zip(k,t,rs)))
    c*=iv.sqrt(I(F(__import__('math').prod(factorial(x)for x in j),__import__('math').prod(factorial(x)for x in (*k,*t)))))
    Z[j]+=c*v*w
 return iv.sqrt(L2(Z))

def read(p):return json.loads(Path(p).read_text(),parse_float=F)
def actual(r):
 # Op prior normalized by sqrt(2h); twin common mean var h -> sqrt2 in shift3.
 P={(t['d'],t['H'],t['W']):iv.sqrt(I(t['norm2_upper']*(1+F(1,10**6))))for t in r['norms']}
 Z=zeros();Z.update(P)
 for j in range(1,max(k[1]for k in P)+1):
  P={k:v/I(j)/(iv.sqrt(I(2)) if not r['twin'] else I(1))for k,v in shift3(P).items()};Z=merge(Z,P)
 return dict(L2=up(iv.sqrt(cap)*L2(Z)),L4=up(iv.sqrt(iv.sqrt(cap))*L4(Z)))

base=actual(read('MH_WEAK_B_FOURSTEP_BULK_HARM_DIRECT_BASE.json'))
outer=actual(read('MH_WEAK_B_FOURSTEP_BULK_HARM_DIRECT_OUTER.json'))
twin=actual(read('MH_WEAK_B_FOURSTEP_BULK_HARM_TWIN.json'))
rho=read('MH_WEAK_B_FOURSTEP_RHO_MOMENTS.json');score=read('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_BOUND.json')
w2=iv.sqrt(I(base['L2'])**2+I(twin['L2'])**2)
out={}
for name,key in [('J','T_L4'),('combined','combined_T_L4')]:
 f=I(score[key])*I(rho['rho_L4'])
 p=f*I(outer['L2']); q=2*f*w2
 out[name]=dict(direct=up(p),actual_K_insertion=up(q),sum=up(p+q))
res=dict(scope='actual centered polynomial bulk×rho harmonic U cross both sides together, common rejection scalar after edge symmetry; V source/twin exact orbit, actual K conditional neighbors, true gates. Bulk×rho nonlinear/OU gradient/tails separate',base=base,outer=outer,twin=twin,mixture_L2=up(w2),prices=out)
Path('MH_WEAK_B_FOURSTEP_QUADRATIC_BULK_HARM_ACTUAL.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
