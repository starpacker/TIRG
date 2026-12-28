"""Projected cubic-vector difference/sum with momentum block contractions.
T × (||Pi y_l³||²−||Pi x³||²), then true eta mean substitution.
"""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from mpmath import iv
iv.dps=45;P=Path(__file__).parent
sys.path.insert(0,str(P.parent/'fn_field_L4'));sys.path.insert(0,str(P.parent))
from harmonic_rejection_T import Traw
from mh_weak_B_short_time_selection import K,W,wickify
from math import factorial,comb
s=[1/(F(int(k))+F(12,5))for k in K];h=F(1,1000)
def I(q):return iv.mpf(q.numerator)/q.denominator
def up(z):return math.nextafter(float(z.b),math.inf)
T=defaultdict(F)
for t,c in Traw().items():
 for u,w in wickify(t,s).items():T[u]+=c*w
V=defaultdict(F)
for t,c in T.items():V[len(t)]+=c*c*math.prod(s[i]for i in t)*math.prod(factorial(k)for k in Counter(t).values())
R=json.loads((P/'CUBE_WICK.json').read_text(),parse_float=F)['rows'];TU=defaultdict(lambda:iv.mpf(0))
for r in R:
 if r['vector']:continue
 e,m=r['source'],r['noise'];B={a:I(c)for a,b,c in r['B']}
 for d,v in V.items():
  TU[d+e,m]+=iv.sqrt(I(v)*sum(comb(d,j)*comb(e,j)*B[j]for j in range(min(d,e)+1)))
  for k in range(1,min(d,e)+1):
   TU[d+e-2*k,m]+=I(F(factorial(k)*comb(d,k)*comb(e,k)))*iv.sqrt(I(F(factorial(d+e-2*k),factorial(d)*factorial(e)))*I(v)*B[k])
def fac(d,e,r):return I(F(factorial(r)*comb(d,r)*comb(e,r)))*iv.sqrt(I(F(factorial(d+e-2*r),factorial(d)*factorial(e))))
Z=defaultdict(lambda:iv.mpf(0))
for r in R:
 if not r['vector']:continue
 e,m=r['source'],r['noise'];B={(a,b):I(c)for a,b,c in r['B']}
 for (d,H),v in TU.items():
  for a in range(min(d,e)+1):
   for b in range(min(H,m)+1):
    Z[d+e-2*a,H+m-2*b]+=v*fac(d,e,a)*fac(H,m,b)*iv.sqrt(B[a,b])
# multiply actual h/144 coefficient
Z={k:v*I(h/144)for k,v in Z.items()}
ref=up(iv.sqrt(sum(v*v for v in Z.values())))
refmean=I(h/144)*sum(TU.get((r['source'],r['noise']),iv.mpf(0))*iv.sqrt(I(r['variance']))for r in R if r['vector'])
refcond=iv.sqrt(sum(v*v for(k,m),v in Z.items()if m==0))
# Normalized mean shift operator shared with local quartic, now H<=6.
modes=[tuple(map(int,k))for k in W];ms=set(modes);S={p:v for p,v in zip(modes,s)};cs=[{(0,0,0):F(1)}]
for j in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in S.items():C[tuple(x+y for x,y in zip(p,q))]+=v*w
 cs.append(C)
Op={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=I(h*sum(s)/2 if g==1 else h/6)/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if tuple(x-y for x,y in zip(p,q))in ms),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def subst(A):
 R=defaultdict(lambda:iv.mpf(0))
 for (d,H),v in A.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r;c=I(F(H*factorial(r)*comb(d,r)*comb(g,r)))*iv.sqrt(I(F(factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    R[j,H-1]+=v*c*Op[g,r]
 return R
A=Z;B=defaultdict(lambda:iv.mpf(0));parts=[]
for j in range(1,7):
 A={k:v/j for k,v in subst(A).items()}
 for k,v in A.items():B[k]+=v
 parts.append(up(iv.sqrt(sum(v*v for v in A.values()))))
tot={k:Z.get(k,iv.mpf(0))+B.get(k,iv.mpf(0))for k in set(Z)|set(B)}
out=dict(scope='T weighted full projected sextic loggate, linear reference and actual nonlinear proposal mean shift; exact momentum block norm majorant',reference_L2_upper=ref,shift_L2_upper=up(iv.sqrt(sum(v*v for v in B.values()))),actual_L2_upper=up(iv.sqrt(sum(v*v for v in tot.values()))),reference_signed_mean_abs_upper=up(refmean),reference_conditional_norm_upper=up(refcond),shift_conditional_norm_upper=up(iv.sqrt(sum(v*v for(k,m),v in B.items()if m==0))),by_order=parts,by_output=[dict(source=k,noise=m,L2_upper=up(v))for(k,m),v in tot.items()])
print({k:v for k,v in out.items()if k!='by_output'},flush=True);(P/'SEXTIC_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
