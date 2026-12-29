"""Exact charge-orbit Gaussian norm of shifted physical score trial times V.
No physical simulation; Bessel upper on actual nu_trial_source only."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import isqrt
import json,hashlib
root=Path(__file__).resolve().parent
src=root/'first_source.py';e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
W=e['W'];WS=e['WS'];s=e['s'];a=e['a'];sig=e['sig'];sub=e['sub'];norm=e['norm'];wigprod=e['wigprod']
trial=root.parent/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'
terms=json.loads(trial.read_text())['terms']
# score_trial.py export normal Wick words? read its source/replay guard separately.
sp=defaultdict(F)
for word,v in terms:
 w=tuple(tuple(k)for k in word);v=F(v);sp[w]+=v
 if len(w)==3:
  from itertools import combinations
  for i,j in combinations(range(3),2):
   if w[i]==e['neg'](w[j]):sp[(w[3-i-j],)]+=v*s(w[i])
sp={w:v for w,v in sp.items()if v}
K=lambda k:9*sum(x*x for x in k)
orb=lambda k:tuple(sorted(map(abs,k)))
orbs=Counter(map(orb,W))
reps=sorted(orbs)
def V(k):
 d=defaultdict(F)
 if k==(0,0,0):
  d[()]=-42+sum((K(p)-21)*s(p)for p in W)
 for p in W:
  q=sub(k,p)
  if q in WS:d[tuple(sorted((p,q)))]+=-9*sum(x*y for x,y in zip(p,q))-21
 return {w:v for w,v in d.items()if v}
def sqrtup(x,D=10**12):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
score2=sum(v*v*norm(w)for w,v in sp.items())
print(json.dumps({'gaussian_score_norm_sq':float(score2),'score_terms':len(sp)},indent=2),flush=True)
weighted=F(0);rows={}
for k in reps:
 z=defaultdict(F)
 vk=V(k)
 neg=e['neg']
 for w,v in sp.items():
  for l,u in vk.items():
   coef=v*u;z[tuple(sorted(w+l))]+=coef
   for i,x in enumerate(w):
    for j,y in enumerate(l):
     if x==neg(y):
      z[tuple(sorted(w[:i]+w[i+1:]+l[:j]+l[j+1:]))]+=coef*s(x)
   if len(w)==3 and len(l)==2:
    for i,j in [(0,1),(0,2),(1,2)]:
     for p,q in [(0,1),(1,0)]:
      if w[i]==neg(l[p]) and w[j]==neg(l[q]):z[(w[3-i-j],)]+=coef*s(w[i])*s(w[j])
 n=defaultdict(F)
 for w,v in z.items():n[len(w)]+=v*v*norm(w)
 gap=K(k)+2+9*sum(map(abs,k))
 z2=sum(n.values());weighted+=orbs[k]*z2/gap
 rows[str(k)]={'orbit':orbs[k],'gap':gap,'rank_norm_sq':{r:float(v)for r,v in n.items()},'total':float(z2)}
 print(str(k),float(z2),flush=True)
cap=sqrtup(F('9.665')*weighted)
out={'scope':'actual Bessel upper on nu_trial=A^-1 delta_mu(s_trial V), analytic gamma exact charge-weighted product; not complete nu bound until score error source paid','trial_sha256':hashlib.sha256(trial.read_bytes()).hexdigest(),'gaussian_score_norm_sq':float(score2),'weighted_gaussian_product_norm_sq':float(weighted),'actual_nu_trial_L2_upper':float(cap),'exact_cap':str(cap),'orbits':rows}
(root/'NU_TRIAL_PRODUCT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
