from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from functools import lru_cache
from math import sqrt
import json
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_r0_peano/first_source.py'
e={'__file__':str(src)};exec(src.read_text().split('base=defaultdict(F)')[0],e)
Fa,G=e['Fa'],e['G'];lam=e['lam'];Dword=e['Dword'];wigprod=e['wigprod'];neg=e['neg'];av=e['av'];sqn=e['sqn'];h=e['h'];expiv=e['expiv'];mid=e['midpoint']
# precompute exact grouping by input side and shifted source rate
def gamma(w,z):
 out=defaultdict(F)
 for i,p in enumerate(w):
  for j,q in enumerate(z):
   if p!=neg(q):continue
   for rr,v in wigprod(w[:i]+w[i+1:],z[:j]+z[j+1:]):out[rr]+=v
 return out
groups=defaultdict(lambda:defaultdict(F))
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Dword(left).items():
  key=(lam(left),lam(right),lam(w));z=groups[key]
  for rr,fac in gamma(w,right).items():z[rr]+=2*sg*v*fac
groups={k:av(v)for k,v in groups.items()}
# exact directed exp brackets from first_source; midpoint preflight with tiny rounding as in parent.
def trial(omega):
 r=h*omega; weights=[v-2*r*u for u,v in zip(e['d1'],e['d2'])]
 @lru_cache(None)
 def B(l):
  return l*l-omega*omega-sum(v*mid(expiv((omega-l)*n*h))/h**2 for n,v in enumerate(weights))
 @lru_cache(None)
 def Bp(l):
  return 2*l+sum(v*n*mid(expiv((omega-l)*n*h))/h for n,v in enumerate(weights))
 def phi(l,m):return (B(m)-B(l))/(l+m)
 def dx(l,m,k):return (phi(k,m)-phi(l,m))/(k-l) if k!=l else (-Bp(l)*(l+m)-(B(m)-B(l)))/(l+m)**2
 out=defaultdict(F)
 for (l,m,k),poly in groups.items():
  w=dx(l,m,k)
  for rr,v in poly.items():out[rr]+=w*v
 return {rr:v for rr,v in out.items()if v}
rows=[]
for w in range(20,101,5):
 p=trial(F(w));z=sqn(p);rows.append((z,w,len(p)))
print(json.dumps({'scope':'analytic comparator filter design only; true higher-order residual not bounded','scan':[{'omega':w,'sd_gamma_N1':sqrt(float(z)),'terms':n}for z,w,n in rows]},indent=2))
b=min(rows)
for w in sorted(set([b[1]-2,b[1]-1,b[1],b[1]+1,b[1]+2,50])):
 p=trial(F(w)); z=sqn(p)
 Dv=defaultdict(F)
 for r,v in p.items():
  if not r:continue
  for rr,c in Dword(r).items():Dv[rr]+=v*c/lam(r)
 Dv=av(Dv)
 print(json.dumps({'omega':w,'sd_N1':sqrt(float(z)),'sd_Dv1':sqrt(float(sqn(Dv)))},indent=2))
