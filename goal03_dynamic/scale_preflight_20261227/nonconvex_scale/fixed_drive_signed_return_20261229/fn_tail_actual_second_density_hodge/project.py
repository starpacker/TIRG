from pathlib import Path
import json
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial
src=Path(__file__).with_name('check.py');e={'__file__':str(src)}
exec(src.read_text().split('bound=F(0)')[0],e)
W=e['W'];WS=e['WS'];sub=e['sub'];neg=e['neg'];s=e['s'];K=e['K'];c=e['c'];G=e['G'];D=e['D'];sqrtup=e['sqrtup'];root=e['root'];counts=e['counts'];a=lambda k:1/s(k)
def normal(poly):
 w=defaultdict(F)
 for r,v in poly.items():
  if not v:continue
  w[r]+=v
  for i,j in combinations(range(len(r)),2):
   if r[i]==neg(r[j]):w[tuple(x for k,x in enumerate(r)if k not in(i,j))]+=v*s(r[i])
 return w
def norm(w):
 z=F(0)
 for r,v in w.items():
  b=v*v
  for k,n in Counter(r).items():b*=factorial(n)*s(k)**n
  z+=b
 return z
def cp(p):
 C=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  coeff=c(k,neg(p))
  if not coeff:continue
  for r,v in G[k].items():C[tuple(sorted(r+(l,)))]+=coeff*v
 return normal(C)
# δγ C = Σ a_p :X_-p C_p:; η_C = −Aγ^-1 δγ C on nonconstant mode.
eta=defaultdict(F)
for p in W:
 for r,v in cp(p).items():
  rr=tuple(sorted(r+(neg(p),)))
  eta[rr]-=a(p)*v/sum(a(k)for k in rr)
# Calculate gradient from Wick scalar coefficient, and residual vector C+gradient eta.
GE=defaultdict(lambda:defaultdict(F))
for r,v in eta.items():
 for k,n in Counter(r).items():
  rr=list(r);rr.remove(k);GE[neg(k)][tuple(rr)]+=n*v
out={};b=F(0)
for p,n in sorted(counts.items()):
 w=cp(p)
 for r,v in GE[p].items():w[r]+=v
 den=K(p)+2+9*sum(map(abs,p));z=norm(w);b+=n*z/den
 out[str(p)]={'weighted_input_norm_sq':float(z),'count':n,'denominator':den}
# Store only finite η_C Wick terms (actual centering requires separate expectation when used)
print(json.dumps({'eta_C_Wick_terms':[[[list(x)for x in r],str(v)]for r,v in sorted(eta.items())if v], 'weighted_true_C_plus_grad_eta_cap':float(sqrtup(D*b)), 'exact_upper':str(sqrtup(D*b)),'by_orbit':out},separators=(',',':')))
