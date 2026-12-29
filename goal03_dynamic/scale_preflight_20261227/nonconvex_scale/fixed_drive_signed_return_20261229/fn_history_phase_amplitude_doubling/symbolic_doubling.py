"""Exact symbolic two-complex-mode doubling self-return, arbitrary OU rates/vertex coefficients."""
import sympy as s
from functools import lru_cache
from collections import defaultdict
l,k,A,B=s.symbols('lambda kappa A B',positive=True)
W=(-2,-1,1,2)
zero=lambda:s.S(0)
rate=lambda p:l if abs(p)==1 else k
S=lambda p:1/rate(p)
wr=lambda x:tuple(sorted(x))
def lam(w):return s.expand(sum(rate(p) for p in w))
@lru_cache(None)
def wickprod(F,G):
 if not F:return ((G,s.S(1)),)
 p=F[0];out=defaultdict(zero)
 for w,c in wickprod(F[1:],G):out[wr((p,)+w)]+=c
 for j,q in enumerate(G):
  if q==-p:
   for w,c in wickprod(F[1:],G[:j]+G[j+1:]):out[w]+=S(p)*c
 return tuple((w,s.factor(v))for w,v in out.items()if v!=0)
@lru_cache(None)
def Bmon(I):
 out=defaultdict(zero)
 for j,p in enumerate(I):
  J=I[:j]+I[j+1:]
  for q in W:
   r=p-q
   if r not in W:continue
   c=A/2 if abs(p)==1 else B
   for w,v in wickprod(J,wr((q,r))):out[w]+=c*v
 return tuple((w,s.factor(v))for w,v in out.items()if v!=0)
def cv0(F,G):return dict(wickprod(F,G)).get((),s.S(0))
@lru_cache(None)
def mu1(I):
 return s.factor(dict(Bmon(I)).get((),s.S(0))/lam(I)) if len(I)==3 else s.S(0)
@lru_cache(None)
def mu2(I):
 return s.factor(sum(c*mu1(w) for w,c in Bmon(I))/lam(I)) if I else s.S(0)
def cv(F,G,mu):return s.factor(sum(c*mu(w) for w,c in wickprod(F,G)))
def add(a,b):
 c=defaultdict(zero);c.update(a)
 for q,v in b.items():c[q]+=v
 return {q:s.factor(v) for q,v in c.items() if s.factor(v)!=0}
def scale(a,c):return {q:s.factor(v*c) for q,v in a.items() if s.factor(v*c)!=0}
def sub(a,b):return add(a,scale(b,-1))
def ep(a):return {(a,0):s.S(1)}
def hmul(a):return {(r,k+1):v for (r,k),v in a.items()}
@lru_cache(None)
def I1(a,b):
 if a==b:return hmul(ep(a))
 return scale(sub(ep(a),ep(b)),1/(b-a))
@lru_cache(None)
def I2(a,b,c):
 if a==b==c:return scale(hmul(hmul(ep(a))),s.Rational(1,2))
 # Reorder repeated arguments first; symmetric integral
 rates=[a,b,c]
 if len(set(rates))==2:
  x=next(v for v in rates if rates.count(v)==2);y=next(v for v in rates if rates.count(v)==1)
  return scale(sub(hmul(ep(x)),I1(x,y)),1/(y-x))
 # distinct no ordering needed
 return scale(sub(I1(a,b),I1(b,c)),1/(c-a))
def term1(f,g):
 a={}
 for w,c in Bmon(g):
  v=c*cv(f,w,mu1)
  if v!=0:a=add(a,scale(I1(lam(g),lam(w)),v))
 return a
def term2(f,g):
 a={}
 for u,v in Bmon(g):
  for w,c in Bmon(u):
   z=v*c*cv0(f,w)
   if z!=0:a=add(a,scale(I2(lam(g),lam(u),lam(w)),z))
 return a
f=wr((1,1,-1));g=(-1,)
static=scale(sub(ep(lam(g)),ep(lam(f))),cv(f,g,mu2))
ans=add(static,sub(term1(f,g),term1(g,f)))
ans=add(ans,sub(term2(f,g),term2(g,f)))
print('symbolic rates and independent coefficients for doubling triad')
print('mu1 triangle:',mu1(wr((1,1,-2))))
print('residual exponential polynomial:',ans)
assert ans=={}
