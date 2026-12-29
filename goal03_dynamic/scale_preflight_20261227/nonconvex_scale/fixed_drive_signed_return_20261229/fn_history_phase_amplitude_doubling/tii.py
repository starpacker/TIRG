"""Gaussian source-only exact rational Wick algebra for actual beta same-mode phase-amplitude.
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
R=3
W=tuple(p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R)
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
   c=F(-9*sum(x*y for x,y in zip(q,r)))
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


# Exact symbolic exponential polynomials sum_{rate,k} c h^k e^(-rate h).
def epadd(a,b):
 z=defaultdict(F);z.update(a)
 for k,v in b.items():z[k]+=v
 return {k:v for k,v in z.items() if v}
def epscale(a,v):return {k:x*v for k,x in a.items() if x*v}
def epsub(a,b):return epadd(a,epscale(b,F(-1)))
def ep_h(a):return {(r,k+1):v for (r,k),v in a.items()}
def ep(r):return {(r,0):F(1)}
@lru_cache(None)
def I1_ep(a,b):
 return ep_h(ep(a)) if a==b else epscale(epsub(ep(a),ep(b)),F(1)/(b-a))
@lru_cache(None)
def I2_ep(a,b,c):
 a,b,c=sorted((a,b,c))
 if a==c:return epscale(ep_h(ep_h(ep(a))),F(1,2))
 if a==b:return epscale(epsub(ep_h(ep(a)),I1_ep(a,c)),F(1)/(c-a))
 if b==c:return epscale(epsub(I1_ep(a,c),ep_h(ep(c))),F(1)/(c-a))
 return epscale(epsub(I1_ep(a,b),I1_ep(b,c)),F(1)/(c-a))
def configure(R0,i,restricted):
 global W,WS,R
 R=R0
 if restricted:
  modes=[i,neg(i),tuple(2*x for x in i),tuple(-2*x for x in i),zero]
  W=tuple(p for p in modes if sum(x*x for x in p)<=R*R)
 else: W=tuple(p for p in product(range(-R,R+1),repeat=3) if sum(x*x for x in p)<=R*R)
 WS=set(W)
 for fn in (wickprod,Bmon,mu1,mu2,exp_iv,I1_iv,I2_iv):fn.cache_clear()
def pair(i):
 # T_ii raw phase amplitude = Re(E[:X_i^2 X_-i:(0) X_-i(h)] - reversed)
 # linear Wick correction 2S_i X_i cancels identically.
 f=wr((i,i,neg(i)));g=wr((neg(i),));A,B=lam(f),lam(g)
 cov2=cv(f,g,mu2)
 def term1(f,g):
  return sum((I1_iv(lam(g),lam(w))*(c*cv(f,w,mu1)) for w,c in Bmon(g) if cv(f,w,mu1)),Iv(0))
 def term2(f,g):
  res=Iv(0)
  for u,a in Bmon(g):
   for w,b in Bmon(u):
    if len(w)!=len(f):continue
    d=cv0(f,w)
    if d:res+=I2_iv(lam(g),lam(u),lam(w))*(a*b*d)
  return res
 interval=(exp_iv(B)-exp_iv(A))*cov2+term1(f,g)-term1(g,f)+term2(f,g)-term2(g,f)
 def term1_ep(f,g):
  res={}
  for w,c in Bmon(g):
   v=c*cv(f,w,mu1)
   if v:res=epadd(res,epscale(I1_ep(lam(g),lam(w)),v))
  return res
 def term2_ep(f,g):
  res={}
  for u,a in Bmon(g):
   for w,b in Bmon(u):
    if len(w)!=len(f):continue
    v=a*b*cv0(f,w)
    if v:res=epadd(res,epscale(I2_ep(lam(g),lam(u),lam(w)),v))
  return res
 exact=epscale(epsub(ep(B),ep(A)),cov2)
 exact=epadd(exact,epsub(term1_ep(f,g),term1_ep(g,f)))
 exact=epadd(exact,epsub(term2_ep(f,g),term2_ep(g,f)))
 assert exact=={},exact
 # derivative order1 and order2 exactly zero
 def first(f,g):return sum((c*cv(f,w,mu1) for w,c in Bmon(g)),F(0))
 def second1(f,g):return sum((-c*cv(f,w,mu1)*(lam(g)+lam(w)) for w,c in Bmon(g)),F(0))
 def second2(f,g):return sum((a*b*cv0(f,w) for u,a in Bmon(g) for w,b in Bmon(u) if len(w)==len(f)),F(0))
 curv1=cov2*(A-B)+first(f,g)-first(g,f)
 curv2=cov2*(B*B-A*A)+second1(f,g)-second1(g,f)+second2(f,g)-second2(g,f)
 assert curv1==0 and curv2==0
 return dict(interval_exact=[str(interval.l),str(interval.u)],interval_float=[float(interval.l),float(interval.u)],first=str(curv1),second=str(curv2),symbolic_all_h_zero=not exact)
if __name__=='__main__':
 import sys,time
 rows=[]
 for R0,i in [(3,(1,1,0)),(3,(1,2,0)),(4,(1,1,0)),(5,(1,2,0)),(5,(1,1,0))]:
  for restricted in ([True,False] if R0 in (3,5) else [True]):
   configure(R0,i,restricted);res=pair(i);res.update(R=R0,charge=i,restricted=restricted,num_modes=len(W));rows.append(res);print(res,flush=True)
 (Path(__file__).parent/'TII_EXACT.json').write_text(json.dumps(rows,indent=2)+'\n')
