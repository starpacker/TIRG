"""Exact E[T² A_h P4_cond] via first diagonal covariance derivative.
Pure rational weighted local moments, no physical data.
"""
import sys,json,math,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import factorial
from mpmath import iv
P=Path(__file__).parent
sys.path.insert(0,str(P.parent/'fn_field_L4'));sys.path.insert(0,str(P.parent))
from harmonic_rejection_T import Traw,h,N,Q,D,nv
from mh_weak_B_short_time_selection import K
iv.dps=45;s=[1/(F(int(k))+F(12,5))for k in K];raw=Traw()
a=[-h/4*q*q*(d*d-1)for q,d in zip(Q,D)];a0=-h/4*nv*sum(q*q for q in Q)
sd=[2*w*v*v for w,v in zip(a,s)];logdet=a0+sum(w*v for w,v in zip(a,s))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0],a[0]*b[1]+a[1]*b[0]
def sc(a,c):return a[0]*c,a[1]*c
zero=(F(0),F(0))
def prod(a):
 z=(F(1),F(0))
 for b in a:z=mul(z,b)
 return z
SS=list(zip(s,sd))
cache={}
def eval_direction(u,k):
 key=(u,k)
 if key in cache:return cache[key]
 w=[sum(c*q**j for j,c in enumerate(u))for q in Q]
 m=[sc(v,x)for v,x in zip(SS,w)]
 poly=defaultdict(lambda:zero)
 def rec(left,keep,p,c):
  if not left:
   kk=(tuple(sorted(keep)),p);poly[kk]=add(poly[kk],c);return
  i=left[0];rec(left[1:],keep+(i,),p,c)
  if p<k and w[i]:rec(left[1:],keep,p+1,mul(c,m[i]))
  for j,n in enumerate(left[1:]):
   if i+n==N-1:rec(left[1:j+1]+left[j+2:],keep,p,mul(c,SS[i]))
 for t,c in raw.items():rec(t,(),0,(c,F(0)))
 J=defaultdict(dict)
 for (t,p),c in poly.items():
  if c!=zero:J[t][p]=c
 W=[zero]*(k+1)
 for t,co in J.items():
  # x covariance symmetric; all field directions even in Fourier.
  assert J[tuple(sorted(N-1-i for i in t))]==co
  n=sc(prod(SS[i]for i in t),math.prod(factorial(j)for j in Counter(t).values()))
  for j,c in co.items():
   for l,d in co.items():
    if j+l<=k:W[j+l]=add(W[j+l],mul(n,mul(c,d)))
 var=tuple(sum(wi*wi*z[i]for wi,z in zip(w,SS))for i in (0,1))
 V=zero
 for j,c in enumerate(W):
  if(k-j)%2:continue
  n=(k-j)//2
  V=add(V,sc(mul(c,prod([var]*n)),F(factorial(k),2**n*factorial(n))))
 derivative=V[1]+logdet*V[0];cache[key]=derivative;return derivative
# P4_cond as local products of four scalar fields (all source):
X=(1,0,0,0);M=(1,-h,0,0);L=(0,-h,0,0);QX=(0,1,0,0);QM=(0,1,-h,0);QQM=(0,0,1,-h)
v=nv*N;cq=nv*sum(Q)
parts=[(F(1,12),[X,L,L,L]),(v/4,[X,L]),(F(1,24),[L,L,L,L]),(v/4,[L,L]),(v*v/8,[]),
(-h/12,[QM,M,M,M]),(h/12,[QX,X,X,X]),(-h*v/4,[QM,M]),(-h*cq/4,[M,M]),(-h*cq*v/4,[]),(h*h/12,[QQM,X,X,X])]
# Combine polarization directional terms before evaluation. Normalize direction by common
# rational scale so proportional sums share cache; moments homogeneous degree k.
P0=defaultdict(F)
for c,fields in parts:
 k=len(fields)
 for mask in range(1<<k):
  u=tuple(sum(F(f[j])for i,f in enumerate(fields)if mask>>i&1)for j in range(4))
  if k and not any(u):continue
  scale=next((x for x in u if x),F(1));un=tuple(x/scale for x in u)
  P0[k,un]+=c*F((-1)**(k-mask.bit_count()),factorial(k))*scale**k
P0={k:c for k,c in P0.items()if c}
print('directions',len(P0),flush=True)
answer=F(0)
for j,((k,u),c)in enumerate(P0.items()):
 val=eval_direction(u,k);answer+=c*val
 if j%8==0:print(j,float(answer),flush=True)
out=dict(scope='exact signed harmonic-conditional/local-quartic-cross E T² A_h P4_cond source Gaussian c2.4',value=[answer.numerator,answer.denominator],display=float(answer),polarization_directions=len(P0))
print(out,flush=True);(P/'CONDITIONAL_CROSS.json').write_text(json.dumps(out,indent=2)+'\n')
