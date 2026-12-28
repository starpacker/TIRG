"""Exact rational finite-Fourier-support check of physical Wick f·G conditional expectation.
This verifies algebra independent of the Gaussian QMC diagnostic."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from functools import lru_cache
from pathlib import Path
import json
from mh_hold_score_interval_line import cv,sm,force,G,dot,S,Q,g
zero=(0,0,0)
def neg(t):return tuple(-z for z in t)
def add(p,q):return tuple(x+y for x,y in zip(p,q))
def case(scale):
 m={zero:F(1,8)*scale};s={zero:F(1,29)}
 for p,z,v in [((1,0,0),F(1,7),F(1,37)),((1,1,0),F(-2,19),F(1,43)),((2,1,0),F(1,11),F(1,61)),((0,0,1),F(3,23),F(1,41))]:
  m[p]=m[neg(p)]=z*scale;s[p]=s[neg(p)]=v
 U=tuple(m);C=lambda p,q:-9*g*sum(x*y for x,y in zip(p,q))
 @lru_cache(None)
 def moment(ts):
  if not ts:return F(1)
  p=ts[0];tt=ts[1:];v=m.get(p,F(0))*moment(tt)
  for i,q in enumerate(tt):
   if q==neg(p):v+=s.get(p,F(0))*moment(tt[:i]+tt[i+1:])
  return v
 triples=defaultdict(list)
 for p,q,r in product(U,repeat=3):triples[add(add(p,q),r)].append((p,q,r))
 exact=F(0)
 for p,q in product(U,repeat=2):
  k=add(p,q)
  if k not in S:continue
  c=C(p,q)
  if not c:continue
  exact+=c*Q[k]*moment(tuple(sorted((p,q,neg(k)))))
  for tri in triples[neg(k)]:exact+=c*moment(tuple(sorted((p,q)+tri)))/6
 f=force(m);Gm=G(m);p0=sum(s.values());mf=sum(g*9*sum(x*x for x in p)*v for p,v in s.items())
 A=defaultdict(F);B=F(0)
 for p,sp in s.items():
  for q,sq in s.items():
   if add(p,q)in S:
    A[q]+=C(p,q)*sp;B+=C(p,q)*sp*sq
 mm=cv(m,m);cross=sum(A[q]*m[q]*mm.get(neg(q),F(0))for q in m)
 calc=dot(f,Gm)+mf*Gm.get(zero,0)+p0*dot(f,m)/2+cross+(mf*p0/2+B)*m[zero]
 assert exact==calc,(exact,calc)
 return dict(scale=float(scale),value=float(calc),exact_difference=str(exact-calc),terms=[float(x)for x in (dot(f,Gm),mf*Gm.get(zero,0),p0*dot(f,m)/2,cross,(mf*p0/2+B)*m[zero])])
out=dict(scope='exact rational Wick algebra on sparse original Fourier source/variance fixtures; not a population estimate',rows=[case(s)for s in (F(1),F(3,2),F(2))]);print(out);(Path(__file__).parent/'MH_WEAK_B_PHYSICAL_SOURCE_WICK_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
