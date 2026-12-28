"""Exact rational interval Wick algebra, pure J, matched xi/L=.280. No physical sampling."""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import product
import argparse,json

class I:
 def __init__(self,l=0,u=None):self.l=F(l);self.u=self.l if u is None else F(u);assert self.l<=self.u
 def __add__(self,o):
  o=o if isinstance(o,I) else I(o);return I(self.l+o.l,self.u+o.u)
 __radd__=__add__
 def __neg__(self):return I(-self.u,-self.l)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return I(o)+-self
 def __mul__(self,o):
  o=o if isinstance(o,I) else I(o);v=[self.l*o.l,self.l*o.u,self.u*o.l,self.u*o.u];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=o if isinstance(o,I) else I(o);assert o.l*o.u>0;return self*I(1/o.u,1/o.l)
 def __rtruediv__(self,o):return I(o)/self
 def __bool__(self):return self.l!=0 or self.u!=0
 def out(self,den=10**15):
  lo=self.l*den;hi=self.u*den;return [str(F(lo.numerator//lo.denominator,den)),str(F(-((-hi.numerator)//hi.denominator),den))]

def atan_inv(n):
 s=F(0)
 for j in range(50):
  s+=F((-1)**j,(2*j+1)*n**(2*j+1))
 return I(s,s+F(1,101*n**101))
pi=16*atan_inv(5)-4*atan_inv(239)
r0=F(9)/(4*F(28,100)**2*pi*pi)
# Round outward for efficient exact downstream denominators.
rr=I(F(r0.out()[0]),F(r0.out()[1])); assert rr.l<=r0.l and rr.u>=r0.u
h=F(1,250)
parser=argparse.ArgumentParser();parser.add_argument('--R',type=int,required=True);parser.add_argument('--full',action='store_true');args=parser.parse_args();R=args.R
b=(1,1,0);c=(1,2,0);z=(0,0,0)
neg=lambda p:tuple(-x for x in p)
add=lambda p,q:tuple(x+y for x,y in zip(p,q))
sub=lambda p,q:tuple(x-y for x,y in zip(p,q))
K=lambda p:9*sum(x*x for x in p)
W=tuple(p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R)
if not args.full:
 keep={z,b,c,sub(c,b),add(b,c),neg(b),neg(c),neg(sub(c,b)),neg(add(b,c))}; W=tuple(p for p in W if p in keep)
WS=set(W)
wr=lambda word:tuple(sorted(word))
rate=lambda p:I(K(p))+rr
S=lambda p:1/rate(p)
lam=lambda word:(sum(K(p) for p in word),len(word))
leval=lambda l,r:F(l[0])+l[1]*r
liv=lambda l:I(leval(l,rr.l),leval(l,rr.u))
@lru_cache(None)
def wickprod(A,B):
 if not A:return ((B,I(1)),)
 p=A[0];a=A[1:];out=defaultdict(I)
 for w,c0 in wickprod(a,B):out[wr((p,)+w)]+=c0
 for j,q in enumerate(B):
  if q==neg(p):
   for w,c0 in wickprod(a,B[:j]+B[j+1:]):out[w]+=S(p)*c0
 return tuple((w,v) for w,v in out.items() if v)
@lru_cache(None)
def Bmon(word):
 out=defaultdict(I)
 for k,p in enumerate(word):
  old=word[:k]+word[k+1:]
  for q in W:
   r=sub(p,q)
   if r not in WS:continue
   coef=-K(q)-K(r)
   if coef:
    for w,v in wickprod(old,wr((q,r))):out[w]+=coef*v
 return tuple((w,v) for w,v in out.items()if v)
@lru_cache(None)
def mu1(word):
 if len(word)!=3:return I(0)
 return dict(Bmon(word)).get((),I(0))/liv(lam(word))
@lru_cache(None)
def mu2(word):
 if not word:return I(0)
 return sum((v*mu1(w) for w,v in Bmon(word)),I(0))/liv(lam(word))
@lru_cache(None)
def cv(A,B,which):return sum((v*(mu1(w) if which==1 else mu2(w) if which==2 else I(not w)) for w,v in wickprod(A,B)),I(0))
@lru_cache(None)
def exp0(a):
 x=a*h;t=F(1);y=t;prev=y
 for j in range(1,61):t*=(-x)/j;prev=y;y+=t
 assert x<60
 return I(prev,y)
@lru_cache(None)
def int10(a,b):return h*exp0(a) if a==b else (exp0(a)-exp0(b))/(b-a)
@lru_cache(None)
def int20(a,b,c):
 a,b,c=sorted((a,b,c))
 if a==c:return h*h*exp0(a)/2
 if a==b:return (h*exp0(a)-int10(a,c))/(c-a)
 if b==c:return (int10(a,c)-h*exp0(c))/(c-a)
 return (int10(a,b)-int10(b,c))/(c-a)
# Integral kernels monotone decreasing in each rate: evaluate interval endpoint rates,
# avoids rate crossing or near-identical denominator ambiguity in interval arithmetic.
def kernel(fun,*ls):
 low=fun(*(leval(l,rr.u) for l in ls));high=fun(*(leval(l,rr.l) for l in ls));return I(low.l,high.u)
f=wr((b,neg(b)));g=wr((c,neg(c)))
term0=cv(f,g,2)*(kernel(exp0,lam(g))-kernel(exp0,lam(f)))
def term1(f,g):
 return sum((v*cv(f,w,1)*kernel(int10,lam(g),lam(w)) for w,v in Bmon(g) if cv(f,w,1)),I(0))
def term2(f,g):
 return sum((a*b0*cv(f,w,0)*kernel(int20,lam(g),lam(u),lam(w)) for u,a in Bmon(g) for w,b0 in Bmon(u) if len(w)==len(f) and cv(f,w,0)),I(0))
t1=term1(f,g)-term1(g,f);t2=term2(f,g)-term2(g,f);ans=term0+t1+t2
print(json.dumps(dict(R=R,n_modes=len(W),full=args.full,mass_bracket=rr.out(),pi_bracket=pi.out(),h=str(h),term0=term0.out(),term1=t1.out(),term2=t2.out(),F_J2=ans.out(),F_J2_decimal=[float(ans.l),float(ans.u)]),indent=2))
