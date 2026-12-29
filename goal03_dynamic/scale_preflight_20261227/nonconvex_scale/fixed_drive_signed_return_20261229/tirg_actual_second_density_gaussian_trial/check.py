from pathlib import Path
from fractions import Fraction as F
from itertools import product,permutations,combinations
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,isqrt
import json,contextlib,io
root=Path(__file__).resolve().parent.parent
src=root/'tirg_actual_score_weighted_residual/check.py'
e={'__file__':str(src)};exec(src.read_text().split('out={};weighted=')[0],e)
W=e['W'];WS=e['WS'];neg=e['neg'];sub=e['sub'];add=e['add'];c=e['c'];a=e['a'];s=e['s'];K=e['K'];normcoef=e['normcoef'];Z=(0,0,0)
data=json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'));alpha=F(json.load(open(root/'tirg_actual_score_weighted_residual/LEDGER_SHIFT.json'))['shift_exact'])
# exact shifted physical sT in Wick basis
S=defaultdict(F)
for rr,vv in data['terms']:
 r=tuple(tuple(k)for k in rr);v=F(vv);S[r]+=v
 if len(r)==3:
  for i,j in combinations(range(3),2):
   if r[i]==neg(r[j]):S[(r[3-i-j],)]+=v*s(r[i])
S={r:v for r,v in S.items()if v}
# actual physical Gaussian solenoidal row Jγ=-δγ M
def J(p):
 z=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l in WS:z[tuple(sorted((k,l)))]+=-a(k)*c(k,neg(p))
 return {r:v for r,v in z.items()if v}
def deriv(poly,k):
 z=defaultdict(F)
 for r,v in poly.items():
  n=r.count(k)
  if n:
   t=list(r);t.remove(k);z[tuple(t)]+=n*v
 return z
# All cross-pair Wick contractions, exact repeated-slot multiplicity.
def wp(A,B):
 if not A:return [(B,F(1))]
 x=A[0];z=defaultdict(F)
 for r,v in wp(A[1:],B):z[tuple(sorted((x,)+r))]+=v
 for j,y in enumerate(B):
  if y==neg(x):
   for r,v in wp(A[1:],B[:j]+B[j+1:]):z[r]+=v*s(x)
 return list(z.items())
def multiply(A,B):
 z=defaultdict(F)
 for r,v in A.items():
  for t,u in B.items():
   for w,k in wp(r,t):z[w]+=v*u*k
 return z
rots=list(product(permutations(range(3)),product((-1,1),repeat=3)))
def rot(p,t):
 ix,sg=t;return tuple(sg[j]*p[ix[j]]for j in range(3))
@lru_cache(None)
def orb(roots):return min(tuple(sorted(rot(k,t)for k in roots))for t in rots)
@lru_cache(None)
def orbfull(roots):return {tuple(sorted(rot(k,t)for k in roots))for t in rots}
counts=Counter(tuple(sorted(map(abs,k)))for k in W)
# scalar correction source δγ*(sT (Jγ+αe0))=−Jγ·∇sT+α a0 :X0 sT:
corr=defaultdict(F)
for p,n in counts.items():
 for r,v in multiply(J(p),deriv(S,p)).items():corr[orb(r)]-=n*v
for r,v in S.items():corr[orb(tuple(sorted(r+(Z,))))]+=alpha*a(Z)*v
assert corr[()]==0
eta={}
for r,v in corr.items():
 if not r or not v:continue
 E=v/sum(a(k)for k in r)/len(orbfull(r))
 for x in orbfull(r):eta[x]=E
# Gaussian gradient trial eta exact check in scalar Wick block:
assert all(v*sum(a(k)for k in r)*len(orbfull(r))==corr[r] for r,v in eta.items() if r==orb(r))
normtot=F(0);rows={}
for p,n in counts.items():
 j=J(p)
 if p==Z:j[()]=alpha
 r=multiply(S,j)
 for k,v in deriv(eta,neg(p)).items():r[k]-=v
 g2=sum(normcoef(k,v)for k,v in r.items()if v)
 floor=K(p)+2+9*sum(p)
 normtot+=n*g2/floor
 rows[str(p)]={'orbit_count':n,'gaussian_residual_sq':float(g2),'weight':floor,'terms':len(r)}
 print(str(p),len(r),float(g2),file=__import__('sys').stderr,flush=True)
D=F('9.665')
def sqrtup(x,T=10**10):return F(isqrt(x.numerator*T*T//x.denominator)+1,T)
cap=sqrtup(D*normtot)
out={'scope':'true explicit second density trial = .5 sT² + eta centered; actual ν_T residual paid by source weighted L2',
 'eta_terms':[[[list(p)for p in r],str(v)]for r,v in sorted(eta.items()) if v],
 'row_norms':rows,'weighted_gauss_residual_sq':float(normtot),'actual_nu_trial_error_upper':float(cap),'exact_upper':str(cap),
 'combined_actual_nu_error_upper':float(cap+F('372.627'))}
print(json.dumps(out,separators=(',',':')))
