"""Actual nonlinear mean shift and rejection budget for frozen signed dual
bilinear residuals. Uses exact rational coefficient-mass guards and
source/proposal chaos tensor product; no new data. Individual term norms
are summed conservatively; no actual dual propagation remainder paid.
"""
import json,math,itertools
from collections import defaultdict,Counter
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
from mh_augmented_direction_covariance import W,K
iv.dps=45;N=123;h=F(1,1000);s=[1/(F(int(k))+F(9,5))for k in K];vr=s+[2*h]*N
d0=[1-h*(int(k)+1)for k in K];modes=[tuple(map(int,p))for p in W];ms=set(modes)
def I(x):
 q=F(x);return iv.mpf(q.numerator)/iv.mpf(q.denominator)
def up(x):return math.nextafter(float(x.b),math.inf)
def zeros():return defaultdict(lambda:I(0))
def add(p,q):return tuple(p[i]+q[i]for i in range(3))
def sub(p,q):return tuple(p[i]-q[i]for i in range(3))
def rev(i):return i//N*N+122-i%N
def addraw(P,t,c,m):
 z=P.setdefault(tuple(sorted(t)),[F(0),F(0)]);z[0]+=c;z[1]+=m
def poly(f,conj=False):
 P={}
 for i in range(int(next(f))):
  a=next(f).split();n=int(a[0]);t=tuple(map(int,a[1:1+n]));v,m=map(F,a[1+n:]);assert m>=abs(v)
  if conj:t=tuple(rev(i)for i in t)
  addraw(P,t,v,m)
 return P
def substitute(P):
 R={}
 for t,(v,m)in P.items():
  for flags in itertools.product((False,True),repeat=len(t)):
   k=F(1);u=[]
   for i,f in zip(t,flags):k*=1 if f else d0[i];u.append(i+N if f else i)
   addraw(R,u,k*v,k*m)
 return R
def norm(P):
 R={}
 def rec(t,left,v,m):
  if not t:addraw(R,left,v,m);return
  i=t[0];rec(t[1:],left+(i,),v,m)
  for j,k in enumerate(t[1:]):
   if rev(i)==k:rec(t[1:j+1]+t[j+2:],left,v*vr[i],m*vr[i])
 for t,(v,m)in P.items():rec(t,(),v,m)
 Z=defaultdict(F)
 for t,(v,m)in R.items():
  # exported mp60 coefficient derivation, absolute mass and outward
  # precision guard 1e-10 relative much larger than source rounding.
  q=(abs(v)+F(1,10**10)*m)**2
  for i in t:q*=vr[i]
  for j in Counter(t).values():q*=math.factorial(j)
  d=sum(i<N for i in t);Z[d,len(t)-d]+=q
 return {k:iv.sqrt(I(v))for k,v in Z.items()}
# same exact frequency-block flattening of actual e_g / sqrt(2h).
cov={p:v for p,v in zip(modes,s)};cs=[{(0,0,0):F(1)}]
for j in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in cov.items():C[add(p,q)]+=v*w
 cs.append(C)
Op={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=(I(h*sum(s)/2)if g==1 else I(h/6))/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if sub(p,q)in ms),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def subst(P):
 Z=zeros()
 for (d,H),v in P.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r;c=I(H*math.factorial(r)*math.comb(d,r)*math.comb(g,r))*iv.sqrt(I(F(math.factorial(j)*math.factorial(H-1),math.factorial(d)*math.factorial(H))))
    Z[j,H-1]+=v*c*Op[g,r]
 return Z
def merge(A,B):
 Z=zeros();Z.update(A)
 for k,v in B.items():Z[k]+=v
 return Z
def delta(P):
 Y=substitute(P);D=dict(Y)
 for t,(v,m)in P.items():addraw(D,t,-v,m)
 d=norm(D);y=norm(Y);S=zeros()
 for i in range(1,4):
  y={k:v/I(i)for k,v in subst(y).items()};S=merge(S,y)
 return d,S,merge(d,S)
def fac(d,e,r):
 return I(math.factorial(r)*math.comb(d,r)*math.comb(e,r))*iv.sqrt(I(F(math.factorial(d+e-2*r),math.factorial(d)*math.factorial(e))))
def prod(A,B,condition=False):
 Z=zeros()
 for (d,H),v in A.items():
  for (e,M),w in B.items():
   if condition and H!=M:continue
   for r in range(min(d,e)+1):
    if condition:Z[d+e-2*r,0]+=fac(d,e,r)*v*w
    else:
     for q in range(min(H,M)+1):Z[d+e-2*r,H+M-2*q]+=fac(d,e,r)*fac(H,M,q)*v*w
 return Z
def nrm(A):return iv.sqrt(sum((v*v for v in A.values()),I(0)))

# Already summed reference polynomial strata: exact H0/H1; exact main H2
# and conservative remaining H2/H>=4; H3 exact when file available.
import ast
def load(f):return json.loads(Path(f).read_text(),parse_float=F)
P=zeros()
for H in range(7):
 data=load(f'MH_WEAK_B_FOURSTEP_DAMP_DUAL_ORBIT_H{H}.json');assert data['target']==H
 for d,v in enumerate(data['variance_by_source_degree']):
  if v>F(1,10**300):P[d,H]=iv.sqrt(I(v*(1+F(1,10**6))))
useH3=True
Q=P;Z=zeros();Z1=zeros();Zhigh=zeros()
for i in range(1,7):
 Q={k:v/I(i)for k,v in subst(Q).items()}
 Z=merge(Z,Q)
 if i==1:Z1=merge(Z1,Q)
 else:Zhigh=merge(Zhigh,Q)
shift_cond={k:v for k,v in Z.items()if k[1]==0}
actual=merge(P,Z)
cv=I('.350956091196209');density2=iv.sqrt(1+cv*cv)
cap=iv.exp(I(F(24,25)))/I('.9037998246297136');rej=I('.00883191115549')
hm=load('MH_WEAK_B_FOURSTEP_DAMP_DUAL_H1_MEAN.json')
# Only H1→H0 is first shift; its signed mean independently exact.
centered={k:v for k,v in Z1.items()if k[1]==0 and k[0]>0}
higher={k:v for k,v in Zhigh.items()if k[1]==0}
mean_price=I(hm['shift_mean_upper'])+cv*nrm(centered)
higher_mean=Zhigh.get((0,0),I(0));higher_centered=nrm({k:v for k,v in higher.items()if k[0]>0})
higher_price=higher_mean+cv*higher_centered
shift_price=I(F(1,2))*(mean_price+higher_price)
reject_price=I(F(1,2))*iv.sqrt(cap*rej/I(2))*nrm(actual)
# Full signed reference correction from frozen source polynomial.
r=load('MH_WEAK_B_FOURSTEP_DAMP_DUAL_SIGNED_ORBIT.json')
variance=I(sum(r['variance_upper'].values())*(1+F(1,10**6)))
reference_lower=I(r['mean_lower'])-cv*iv.sqrt(variance)
total_lower=reference_lower-shift_price-reject_price
out=dict(scope='entire 18 actual signed K residual corrections for frozen exact reference damping A/B and fixed-matrix J dual D/F; no dual approximation remainder or main circulation bound',exact_H3=useH3,gaussian_reference_increment_product_upper=up(nrm(P)),actual_cond_shift_upper=up(nrm(shift_cond)),actual_joint_shift_upper=up(nrm(Z)),actual_gaussian_increment_product_upper=up(nrm(actual)),physical_shift_price=up(shift_price),first_shift_centered_norm=up(nrm(centered)),first_shift_signed_mean_upper=hm["shift_mean_upper"].__float__(),higher_shift_cond_norm=up(nrm(higher)),higher_mean_upper=up(higher_mean),higher_centered_upper=up(higher_centered),physical_reject_price=up(reject_price),reference_signed_lower=math.nextafter(float(reference_lower.a),-math.inf),total_signed_correction_lower=math.nextafter(float(total_lower.a),-math.inf),ref_norm_strata={str(k):up(v)for k,v in P.items()},shift_cond_strata={str(k):up(v)for k,v in shift_cond.items()})
Path('MH_WEAK_B_FOURSTEP_DAMP_DUAL_ORBIT_DIRECTED.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
