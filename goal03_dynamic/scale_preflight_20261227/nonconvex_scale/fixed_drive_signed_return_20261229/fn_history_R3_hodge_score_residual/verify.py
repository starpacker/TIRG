"""True R3 Hodge score gradient residual via weighted 2-form Bochner.
Exact quartic coefficient aggregation and true static intervals, no physical data."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache
from collections import Counter,defaultdict
from math import factorial,isqrt
import json,contextlib,io,hashlib
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'
env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],env)
W=env['W']; WS=env['WS']; PL=env['PL'];PU=env['PU'];quartic=env['quartic'];canonical=env['canonical']
add=env['add'];neg=env['neg'];sub=env['sub']; s=env['s'];a0=env['a']
K=lambda p:9*sum(x*x for x in p);m=F(5,2);a=lambda k:K(k)+m
@lru_cache(None)
def cc(k,l):
 j=neg(add(k,l))
 if k not in WS or l not in WS or j not in WS:return F(0)
 return F(2*(K(l)-K(k)))/(a(k)+a(l)+a(j))
@lru_cache(None)
def w(k,l):
 p=add(k,l)
 if p not in WS:return F(0)
 return (a(k)*cc(k,neg(p))+a(l)*cc(l,neg(p)))/2
rots=list(product(permutations(range(3)),product((-1,1),repeat=3)))
def rot(p,r):
 ix,sg=r;return tuple(sg[j]*p[ix[j]] for j in range(3))
@lru_cache(None)
def HHraw(x,y):
 return sum(cc(sub(x,l),l)*cc(sub(neg(y),l),l)for l in W)
@lru_cache(None)
def HH(x,y):
 cand=min(tuple(sorted((rot(x,r),rot(y,r)))) for r in rots)
 return HHraw(*cand)
# polynomial constant and degree2 coefficients, collect cancellations BEFORE interval.
con=F(0);lin=defaultdict(F)
# norm of Wγ mean removal at output0:
z0=sum(w(k,neg(k))*s(k) for k in W)
con+=z0*z0
for k in W:lin[k]+=-2*z0*w(k,neg(k))
# ∇M norm, Hess kinetic and -2〈dV,M〉
for k in W:
 for l in W:
  c=cc(k,l)
  if not c:continue
  j=neg(add(k,l))
  con+=c*c/2
  lin[j]+=a0[k]*c*c-2*(K(l)-K(k))*c
# dM=0 by cyclic triangle telescoping; test algebra exact.
for k in W:
 for l in W:
  j=neg(add(k,l))
  if j in WS:assert cc(k,l)+cc(l,j)+cc(j,k)==0
# True Gaussian Wγ norm consistency (Wick2 multilinear output)
g2=F(0)
for p in W:
 terms=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l in WS: terms[tuple(sorted((k,l)))]+=w(k,l)
 for roots,v in terms.items():
  n=(2 if roots[0]==roots[1] else 1)*s(roots[0])*s(roots[1]);g2+=v*v*n
# Previous exact γ norm upper 52.099335, ensure signs and metric.
assert F(5209933,100000)**2<g2<F(52099336,1000000)**2
# Group cubic orbit squared modes lin; actual true P symmetry, all coefficients.
linlo=linhi=con
for k,v in lin.items():
 if v>=0:linlo+=v*PL[k];linhi+=v*PU[k]
 else:linlo+=v*PU[k];linhi+=v*PL[k]
# enumerate unordered retained quartet roots total0; cubic orbit reps.
allroots=set()
for k,l,j in combinations_with_replacement(W,3):
 p=neg(add(add(k,l),j))
 if p in WS and p>=j:allroots.add((k,l,j,p))
pending=set(allroots);numquart=len(allroots);count=0;ql=qu=F(0);qg=F(0);gn=F(0);qparts={'power':[F(0),F(0)],'other':[F(0),F(0)]}
# Gaussian quartic expectation exact.
def gm(roots):
 k,l,j,p=roots;return sum(s(k)*s(y) for y,u,v in [(l,j,p),(j,l,p),(p,l,j)] if k==neg(y) and u==neg(v))
while pending:
 roots=min(pending)
 orbit={tuple(sorted(rot(k,r)for k in roots))for r in rots}
 assert orbit<=allroots
 pending-=orbit;count+=1
 coef=F(0)
 for i,j in combinations(range(4),2):
  u,v=[k for k in range(4)if k not in (i,j)]
  coef+=w(roots[i],roots[j])*w(roots[u],roots[v])+HH(roots[i],roots[j])/2
 mult=F(4,len(orbit)) if False else F(4*len(orbit))
 for n in Counter(roots).values(): mult/=factorial(n)
 coef*=mult
 if not coef:continue
 l,h=quartic(canonical(roots))
 if coef>=0:lo,hi=coef*l,coef*h
 else:lo,hi=coef*h,coef*l
 ql+=lo;qu+=hi;qg+=coef*gm(roots)
 ispower=any(roots[i]==neg(roots[j])for i,j in combinations(range(4),2))
 part=qparts['power' if ispower else 'other'];part[0]+=lo;part[1]+=hi
# γ exact total cancellation check: combined true formula Hess r=1 +quartic evaluated γ
# is NOT zero (μ Hess differs). Instead verify Wγ separate identity in known Gaussian norms.
# Recover known gamma Witzenbock identity:
gH=F(0);gCross=F(0);gGrad=F(0)
for k in W:
 for l in W:
  c=cc(k,l)
  if not c:continue
  j=neg(add(k,l));gGrad+=c*c/2;gH+=a(k)*c*c*s(j)
  gCross+= (K(l)-K(k))*c*s(j)
assert g2==gCross and g2==gGrad+gH
lo=linlo+ql;hi=linhi+qu
def sqrtup(x,n=10**8):return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
out={'scope':'true passive R3 weighted 2form gradient error upper, no physical data','quartets':numquart,'cubic_orbits':count,'gauss_Hodge_identity_exact':True,'gauss_j_L2':float(sqrtup(g2)),'constant':float(con),'quadratic_plus_constant_interval':[float(linlo),float(linhi)],'quartic_interval':[float(ql),float(qu)],'quartic_parts':{k:[float(x)for x in v]for k,v in qparts.items()},'total_squared_interval':[float(lo),float(hi)],'true_score_gradient_error_upper':float(sqrtup(max(hi,F(0)))),'source_dependency_SHA256':hashlib.sha256(src.read_bytes()).hexdigest()}
print(json.dumps(out,indent=2))
