"""Gaussian source-only exact rational Wick algebra for pure J power arrow.
No actual physical paths/simulation; m=1, D=1, R3, h=.004 math reference.
Only kernel exponentials are evaluated high precision.
"""
from itertools import product
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
import mpmath as mp,json
from pathlib import Path
mp.mp.dps=75
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--R',type=int,default=3);parser.add_argument('--ratio',default='0');parser.add_argument('--restricted',action='store_true')
parser.add_argument('--j',default='1');parser.add_argument('--eps',default='0')
args=parser.parse_args(); jscale=F(args.j); eps=F(args.eps)
R=args.R;ratio=F(args.ratio)
W=tuple(p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R)
if args.restricted:
 B=(1,1,0);C=(1,2,0);E=(0,1,0);D=(2,3,0)
 keep={(0,0,0),B,C,E,D,*(tuple(-v for v in k) for k in (B,C,E,D))}
 W=tuple(p for p in W if p in keep)
WS=set(W)
neg=lambda p:tuple(-x for x in p)
add=lambda p,q:tuple(x+y for x,y in zip(p,q))
sub=lambda p,q:tuple(x-y for x,y in zip(p,q))
K=lambda p:9*sum(x*x for x in p)
m=F(1);h=F(1,250)
rate=lambda p:F(K(p))+m
S=lambda p:1/rate(p)
wr=lambda word:tuple(sorted(word))
lam=lambda word:sum((rate(p) for p in word),F(0))
zero=(0,0,0)
# Wick product cross contractions only (both factors internally normal ordered).
@lru_cache(None)
def wickprod(A,B):
 if not A:return ((B,F(1)),)
 p=A[0];a=A[1:];out=defaultdict(F)
 for w,c in wickprod(a,B):out[wr((p,)+w)]+=c
 for j,q in enumerate(B):
  if q==neg(p):
   for w,c in wickprod(a,B[:j]+B[j+1:]):out[w]+=S(p)*c
 return tuple((w,c) for w,c in out.items()if c)
# F_J=2φΔφ, symmetric convolution coefficient −(Kp+Kq).
# Its Gaussian mean-zero field compensation exactly removes the constant term.
@lru_cache(None)
def Bmon(I):
 out=defaultdict(F)
 for k,p in enumerate(I):
  J=I[:k]+I[k+1:]
  for q in W:
   r=sub(p,q)
   if r not in WS:continue
   c=jscale*(ratio*F(K(p)+K(q)+K(r),2)-F(K(q)+K(r)))-eps/2
   if not c:continue
   for w,x in wickprod(J,wr((q,r))):out[w]+=c*x
 return tuple((w,c) for w,c in out.items()if c)
@lru_cache(None)
def mu1(I):
 if len(I)!=3:return F(0) # pure quadratic Wick source no mean field at Gaussian reference
 return dict(Bmon(I)).get((),F(0))/lam(I)
@lru_cache(None)
def mu2(I):
 if not I:return F(0)
 return sum((c*mu1(w) for w,c in Bmon(I)),F(0))/lam(I)
def cv(A,B,mu):return sum((c*mu(w)for w,c in wickprod(A,B)),F(0))
def cv0(A,B):return dict(wickprod(A,B)).get((),F(0))
def mf(x):return mp.mpf(x.numerator)/x.denominator
def exp(x):return mp.exp(-mf(x*h))
def I1(a,b):
 return mf(h)*exp(a) if a==b else (exp(a)-exp(b))/mf(b-a)
def I2(a,b,c):
 # symmetric divided difference; all rates nonnegative
 a,b,c=sorted((a,b,c))
 if a==c:return mf(h)**2*exp(a)/2
 if a==b:
  return (mf(h)*exp(a)-I1(a,c))/mf(c-a)
 if b==c:
  return (I1(a,c)-mf(h)*exp(c))/mf(c-a)
 return (I1(a,b)-I1(b,c))/mf(c-a)
# Exact rational alternating Taylor enclosures of exp(−x).
class Iv:
 def __init__(self,l,u=None):self.l=F(l);self.u=self.l if u is None else F(u)
 def __add__(self,o):
  o=o if isinstance(o,Iv) else Iv(o);return Iv(self.l+o.l,self.u+o.u)
 __radd__=__add__
 def __neg__(self):return Iv(-self.u,-self.l)
 def __sub__(self,o):return self+-o
 def __mul__(self,o):
  if isinstance(o,Iv):
   vals=[self.l*o.l,self.l*o.u,self.u*o.l,self.u*o.u];return Iv(min(vals),max(vals))
  return Iv(min(self.l*o,self.u*o),max(self.l*o,self.u*o))
 __rmul__=__mul__
 def __truediv__(self,o):return self*F(1,o)
@lru_cache(None)
def exp_iv(a):
 x=a*h;t=F(1);y=t;prev=y
 for j in range(1,61):
  t*=(-x)/j;prev=y;y+=t
 assert x<60
 # 59th (odd) lower, 60th even upper via alternating tail
 return Iv(prev,y)
@lru_cache(None)
def I1_iv(a,b):
 return exp_iv(a)*h if a==b else (exp_iv(a)-exp_iv(b))/(b-a)
@lru_cache(None)
def I2_iv(a,b,c):
 a,b,c=sorted((a,b,c))
 if a==c:return exp_iv(a)*(h*h/2)
 if a==b:return (exp_iv(a)*h-I1_iv(a,c))/(c-a)
 if b==c:return (I1_iv(a,c)-exp_iv(c)*h)/(c-a)
 return (I1_iv(a,b)-I1_iv(b,c))/(c-a)
def pair(p,q):
 f=wr((p,neg(p)));g=wr((q,neg(q)));A,B=lam(f),lam(g)
 cov2=cv(f,g,mu2)
 term0=mf(cov2)*(exp(B)-exp(A))
 def term1(f,g):
  return sum((mf(c*cv(f,w,mu1))*I1(lam(g),lam(w)) for w,c in Bmon(g)if cv(f,w,mu1)),mp.mpf(0))
 def term2(f,g):
  res=mp.mpf(0)
  for u,a in Bmon(g):
   for w,b in Bmon(u):
    if len(w)!=len(f):continue
    d=cv0(f,w)
    if d:res+=mf(a*b*d)*I2(lam(g),lam(u),lam(w))
  return res
 x=term1(f,g)-term1(g,f);y=term2(f,g)-term2(g,f)
 def term1_iv(f,g):
  return sum((I1_iv(lam(g),lam(w))*(c*cv(f,w,mu1)) for w,c in Bmon(g)if cv(f,w,mu1)),Iv(0))
 def term2_iv(f,g):
  res=Iv(0)
  for u,a in Bmon(g):
   for w,b in Bmon(u):
    if len(w)!=len(f):continue
    d=cv0(f,w)
    if d:res+=I2_iv(lam(g),lam(u),lam(w))*(a*b*d)
  return res
 interval=(exp_iv(B)-exp_iv(A))*cov2+term1_iv(f,g)-term1_iv(g,f)+term2_iv(f,g)-term2_iv(g,f)
 lo=interval.l*10**12;hi=interval.u*10**12
 ilo=lo.numerator//lo.denominator; ihi=-((-hi.numerator)//hi.denominator)
 # exact F'' coefficient independent of exp, check analytic derivative of semigroup.
 def second1(f,g):
  return sum((-c*cv(f,w,mu1)*(lam(g)+lam(w)) for w,c in Bmon(g)),F(0))
 def second2(f,g):
  return sum((a*b*cv0(f,w) for u,a in Bmon(g)for w,b in Bmon(u)if len(w)==len(f)),F(0))
 curv=cov2*(B*B-A*A)+second1(f,g)-second1(g,f)+second2(f,g)-second2(g,f)
 # true Gaussian static triad source check against curl for pure J vertex
 sh=wr((p,q,neg(add(p,q))))
 sl=wr((p,neg(q),sub(q,p)))
 return dict(p=p,q=q,mu2_cov=str(cov2),term_mu2=str(term0),term_mu1=str(x),term_mu0=str(y),F_h_J2=str(term0+x+y),F_h_J2_outer_rational_interval=[str(F(ilo,10**12)),str(F(ihi,10**12))],F_internal_interval_width=str(mf(interval.u-interval.l)),F_second_J2=str(curv),static_triad_minus=str(mu1(sl)if all(k in WS for k in sl)else F(0)),static_triad_plus=str(mu1(sh)if all(k in WS for k in sh)else F(0)))
out=pair((1,1,0),(1,2,0))
print(json.dumps({'R':R,'ratio':str(ratio),'j':str(jscale),'eps':str(eps),'restricted':args.restricted,'n_modes':len(W),'out':out},indent=2))
