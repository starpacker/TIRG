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
def merge(A,B):
 R=zeros();R.update(A)
 for k,v in B.items():R[k]+=v
 return R
def nrm4(A,vr):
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
  key=tuple(sum(i//N==g for i in t)for g in range(4));Z[key]+=nrm
 return {k:iv.sqrt(I(v))for k,v in Z.items()}
def shift4(P,twin):
 Z=zeros()
 for (d,H,W,U),nrm in P.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    fac=I(H*factorial(r)*comb(d,r)*comb(g,r))*iv.sqrt(I(F((2 if twin else 1)*factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    Z[j,H-1,W,U]+=nrm*Op[g,r]*fac
 return Z
def L2(A):return iv.sqrt(sum((v*v for v in A.values()),I(0)))
def lin(k,block):return {k+N*block:F(1)}
def addlin(*parts):
 Z=defaultdict(F)
 for P,c in parts:
  for i,v in P.items():Z[i]+=v*c
 return Z
def node(k,typ,twin):
 if typ=='X':return lin(k,0)
 if typ=='Y' and not twin:return addlin((lin(k,0),d0[k]),(lin(k,1),F(1)))
 if twin:return addlin((lin(k,0),d0[k]),(lin(k,1),F(1)),(lin(k,2),F(1 if typ=='Y' else -1)))
 raise ValueError(typ)
def inner(k,X,fac):return addlin((X,d0[k]),(lin(k,3),fac))
def polyadd(A,forms,c):
 for choices in product(*(p.items()for p in forms)):
  t=tuple(i for i,v in choices);v=c*__import__('math').prod(v for i,v in choices)/2
  addraw(A,t,v);addraw(A,tuple(rev(i)for i in t),v)
cs=list(map(F,('-.32214523903207487','.055769820959041455','-.9450461216465383')))
cam=[idx[k]for k in Cams];rows=[]
for twin in (False,True):
 for which in (('base',)if twin else ('base','outer')):
  # V(X,Y), twin V(Z,Y); the reversed twin has same joint moment by exchange.
  A=defaultdict(F)
  for rr,rid in rots:
   for l in range(3):
    p,q,r=[int(rid[cam[k]])for k in ((l+1)%3,(l+2)%3,l)]
    c=cs[l]/len(rots)
    if which=='outer':c*=D[p]*D[q]+D[r]
    xp,xq,xr=[node(k,'Z' if twin else 'X',twin)for k in (p,q,r)]
    yp,yq,yr=[node(k,'Y',twin)for k in (p,q,r)]
    A0=h*sum(s)/2*(d0[p]+d0[q]);B0=h*sum(s)/2
    # V= conjugate L_a(X,ξ) * U_b^harm(Y) − conjugate U_a^harm(Y)*L_b(X,ξ).
    # L harmonic exact factor -h² Q² [m+ξ][m+ξ/2], m=d0 X (inner nonlinear correction separate).
    polyadd(A,[inner(p,xp,F(1)),inner(q,xq,F(1,2)),yr],-c*h*h*Q[p]**2*B0)
    polyadd(A,[inner(q,xq,F(1)),inner(p,xp,F(1,2)),yr],-c*h*h*Q[q]**2*B0)
    polyadd(A,[yp,yq,inner(r,xr,F(1))],c*A0*h*h*Q[r]**2)
  vr0=s+[h if twin else 2*h]*N+[h]*N+[2*h]*N
  B=nrm4(A,vr0);Z=zeros();Z.update(B)
  for j in range(1,max(k[1]for k in B)+1):B={k:v/I(j)for k,v in shift4(B,twin).items()};Z=merge(Z,B)
  S=iv.sqrt(cap)*L2(Z)
  rows.append(dict(twin=twin,weight=which,raw=len(A),actual_outer_shift_L2=up(S)))
  print(rows[-1],flush=True)
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
rho=read('MH_WEAK_B_FOURSTEP_RHO_MOMENTS.json');score=read('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_BOUND.json')
a,b,c=[I(r['actual_outer_shift_L2'])for r in rows];w2=iv.sqrt(a*a+c*c)
out={}
for name,key in [('J','T_L4'),('combined','combined_T_L4')]:
 fac=I(score[key])*I(rho['rho_L4'])
 out[name]=dict(direct=up(fac*b),actual_K_insertion=up(2*fac*w2),sum=up(fac*(b+2*w2)))
res=dict(scope='harmonic part of OU gate gradient × common rho linear Wick part of U_N, mixed both directions and exact true K twin, outer actual nonlinear shift; inner nonlinear mean correction and all quartic/N² log derivative components remain separate',rows=rows,prices=out)
Path('MH_WEAK_B_FOURSTEP_QUADRATIC_OUH_NLINEAR_ACTUAL.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
