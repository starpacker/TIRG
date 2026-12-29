"""Pure math first-order comparator Peano polynomial preflight, no simulation.
No assertion this is actual r0, nor that actual remainder is paid."""
from fractions import Fraction as F
from itertools import product,permutations,combinations
from collections import defaultdict,Counter
from pathlib import Path
from functools import lru_cache
from math import factorial,isqrt
import json
h=F(1,250);om=F(50);r=h*om
W=[k for k in product(range(-3,4),repeat=3)if sum(x*x for x in k)<=9];WS=set(W)
neg=lambda k:tuple(-x for x in k);add=lambda k,l:tuple(x+y for x,y in zip(k,l));sub=lambda k,l:tuple(x-y for x,y in zip(k,l))
a=lambda k:9*sum(x*x for x in k)+F(5,2);s=lambda k:1/a(k);sig=sum(map(s,W));d=-F(3,2)+sig/2
Fa=tuple(sorted(((1,0,0),(-1,-1,0),(-1,-1,0))));G=((1,2,0),)
lam=lambda w:sum(map(a,w))
d1=[F(k,12)for k in (-25,48,-36,16,-3)];d2=[F(k,12)for k in (35,-104,114,-56,11)];weights=[v-2*r*u for u,v in zip(d1,d2)]
def down(x,D=10**22):return F((x.numerator*D)//x.denominator,D)
def up(x,D=10**22):return -down(-x,D)
@lru_cache(None)
def expiv(x):
 if x<0:
  l,u=expiv(-x);return down(1/u),up(1/l)
 t=z=F(1)
 for i in range(1,101):t*=x/i;z+=t
 assert x<102
 tail=t*x/101/(1-x/102)
 return down(z),up(z+tail)
@lru_cache(None)
def BB(l):
 z=[l*l-r*r/(h*h)]*2
 for n,w in enumerate(weights):
  e=expiv((om-l)*n*h);f=-w/(h*h)
  z[0]+=f*e[0 if f>=0 else 1];z[1]+=f*e[1 if f>=0 else 0]
 return down(z[0]),up(z[1])
def Bprime(l):
 z=[2*l]*2
 for n,w in enumerate(weights):
  e=expiv((om-l)*n*h);f=w*n/h
  z[0]+=f*e[0 if f>=0 else 1];z[1]+=f*e[1 if f>=0 else 0]
 return down(z[0]),up(z[1])
def divdiff(b,c):
 if b==c:return Bprime(b)
 bl,bh=BB(b);cl,ch=BB(c);den=b-c;vv=[(bl-ch)/den,(bh-cl)/den];return down(min(vv)),up(max(vv))
def midpoint(x):return (x[0]+x[1])/2
@lru_cache(None)
def wigprod(A,B):
 if not A:return ((B,F(1)),)
 p=A[0];rest=A[1:];out=defaultdict(F)
 for w,v in wigprod(rest,B):out[tuple(sorted((p,)+w))]+=v
 for i,q in enumerate(B):
  if q==neg(p):
   for w,v in wigprod(rest,B[:i]+B[i+1:]):out[w]+=s(p)*v
 return tuple(out.items())
@lru_cache(None)
def Dk(k):
 out=defaultdict(F);out[(k,)]+=d
 for p in W:
  for q in W:
   l=sub(sub(k,p),q)
   if l in WS:out[tuple(sorted((p,q,l)))]+=F(1,6)
 return tuple(out.items())
def Dword(w):
 out=defaultdict(F)
 for i,k in enumerate(w):
  rest=w[:i]+w[i+1:]
  for z,v in Dk(k):
   for zz,fac in wigprod(z,rest):out[zz]+=v*fac
 return {w:v for w,v in out.items()if v}
def norm(w):
 z=F(1)
 for k,n in Counter(w).items():z*=factorial(n)*s(k)**n
 return z
rots=list(product(permutations(range(3)),product((-1,1),repeat=3)))
@lru_cache(None)
def orb(w):
 images={tuple(sorted(tuple(sg[j]*k[ix[j]]for j in range(3))for k in w))for ix,sg in rots}
 return min(images),len(images)
# orbit average represented by TOTAL coefficient on orbit
def av(d):
 out=defaultdict(F)
 for w,v in d.items():out[orb(w)[0]]+=v
 return {w:v for w,v in out.items()if v}
def sqn(d):
 return sum(v*v*norm(w)/orb(w)[1]for w,v in d.items()if w)
base=defaultdict(F);base[tuple(sorted(Fa+G))]=midpoint(BB(lam(G)))-midpoint(BB(lam(Fa)))
m=defaultdict(F)
for left,right,sign in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Dword(right).items():
  coef=midpoint(divdiff(lam(w),lam(right)))
  for z,f in wigprod(left,w):m[z]+=sign*v*coef*f
p0=av(base);p1=av(m)
ph=defaultdict(F,p0)
for w,v in p1.items():ph[w]+=v
def sr(x):return float(x)**.5
def ranks(poly):
 d={}
 for k in sorted(set(map(len,poly))):
  d[k]=sr(sqn({w:v for w,v in poly.items()if len(w)==k}))
 return d
out={'scope':'analytic Gaussian comparator first Fréchet correction to true-generator Peano multiplier; actual remainder NOT bounded','lambda_F_G':[float(lam(Fa)),float(lam(G))],'B_F_G':[list(map(float,BB(lam(Fa)))),list(map(float,BB(lam(G))))],'base_scalar':float(next(iter(base.values()))),'base_sd_gamma':sr(sqn(p0)),'first_order_sd_gamma':sr(sqn(p1)),'full_sd_gamma':sr(sqn(ph)),'orbits_by_rank':dict(Counter(map(len,ph))),'first_order_rank_norms':ranks(p1)}
Path(__file__).with_name('FIRST_SOURCE.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
# save exact sparse orbit polynomial and A_gamma inverse trial, no physical data.
rows=[{'word':w,'coef':str(v),'v0':str(v/lam(w)) if w else '0'}for w,v in sorted(ph.items())if v]
Path(__file__).with_name('FIRST_ROWS.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
