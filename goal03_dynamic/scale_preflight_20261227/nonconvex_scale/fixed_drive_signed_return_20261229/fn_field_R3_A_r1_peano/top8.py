"""Complete selected low-rank trial residual for r1 comparator and true polynomial part. No trajectories."""
from pathlib import Path
import json
from itertools import combinations
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_r0_peano/first_source.py'
env={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F);')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
# Physical shifted B vector Wick rows at gamma mass 5/2 exactly.
@lru_cache(None)
def Bk(k):
 out=defaultdict(F)
 if k==(0,0,0): out[()]= -42+sum((9*sum(x*x for x in p)-21)*s(p) for p in W)
 for p in W:
  q=sub(k,p)
  if q in WS:out[tuple(sorted((p,q)))]+=-9*sum(x*y for x,y in zip(p,q))-21
 return tuple((r,v)for r,v in out.items()if v)
def Bword(w):
 out=defaultdict(F)
 for i,k in enumerate(w):
  for z,v in Bk(k):
   for zz,fac in wigprod(z,w[:i]+w[i+1:]):out[zz]+=v*fac
 return {w:v for w,v in out.items()if v}
def avg_add(out,poly,scale=F(1)):
 for w,v in poly.items():out[orb(w)[0]]+=scale*v
def act_orbit(poly,op):
 out=defaultdict(F)
 for w,v in poly.items():
  if w and v:avg_add(out,op(w),v)
 return {w:v for w,v in out.items()if v}
def plus(*args):
 out=defaultdict(F)
 for poly,scale in args:
  for w,v in poly.items():out[w]+=v*scale
 return {w:v for w,v in out.items()if v}
def gap_poly(poly):
 return {w:v/lam(w) for w,v in poly.items()if w and v}
def Au(poly):
 return plus(({w:lam(w)*v for w,v in poly.items()if w},F(1)),(act_orbit(poly,Dword),F(1)))
# Exact r1_gamma finite-lag multiplier divided difference; choose midpoint rational with interval rounding ledger.
raw=defaultdict(F);radius=defaultdict(F)
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Bword(right).items():
  lo,hi=divdiff(lam(w),lam(right));coef=(lo+hi)/2;err=(hi-lo)/2
  for z,factor in wigprod(left,w):
   raw[orb(z)[0]]-=sg*v*factor*coef
   radius[orb(z)[0]]+=abs(v*factor)*err
r1={w:v for w,v in raw.items()if v}
ff=orb(tuple(sorted(Fa+G)))[0]
v0={ff:(midpoint(BB(lam(G)))-midpoint(BB(lam(Fa))))/lam(ff)}
target=plus((r1,F(1)),(act_orbit(v0,Bword),F(1)))
# keep only degree <=3 in u: intentionally no truncation in residual Au.
high=sorted(((v*v*norm(w)/orb(w)[1],w,v) for w,v in target.items()if len(w)==5),reverse=True)
print("rank5 top8 coverage",float(sum(z for z,w,v in high[:8])/sum(z for z,w,v in high)),flush=True)
sel={w:v for _,w,v in high[:8]}
u0=gap_poly({**{w:v for w,v in target.items()if len(w)<=3},**sel})
M=plus((Au(u0),F(1)),(target,-F(1)))
def sd(poly):
 return sqn(poly)**.5 if False else float(sqn(poly))**.5
def ledger(poly):
 return {'mean':float(poly.get((),0)),'sd':sd(poly),'by_rank':{str(k):{'orbits':sum(len(w)==k for w in poly),'sd':sd({w:v for w,v in poly.items()if len(w)==k})}for k in sorted(set(map(len,poly)))},'variance_exact':str(sqn(poly))}
# Exact polynomial block after compatible vpol/upol: Mpol=2Re[Gamma(F,BG)-Gamma(G,BF)].
def gamma_words(A,B):
 z=defaultdict(F)
 for i,p in enumerate(A):
  for j,q in enumerate(B):
   if p==neg(q):
    for r,v in wigprod(A[:i]+A[i+1:],B[:j]+B[j+1:]):z[r]+=v
 return z
Mp=defaultdict(F)
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Bword(right).items():avg_add(Mp,gamma_words(left,w),2*sg*v)
Mp={w:v for w,v in Mp.items()if v}
# Add u_corr=−A_gamma^-1 Mpol, true polynomial M residual =−D A_gamma^-1 Mpol.
uc=gap_poly({w:-v for w,v in Mp.items()})
Mc=plus((Mp,F(1)),(Au(uc),F(1)))
res={'scope':'Exact true polynomial block and reference OU r1 residual, complete all generated outside retained rank. Actual propagation remainder not included.',
 'r1_gamma':ledger(r1),'r1_gamma_rounding_sd_bound':sd(radius),'v0':{str(w):str(v)for w,v in v0.items()},
 'rank3_u0':ledger(u0),'M_gamma_trial_complete':ledger(M),'actual_Mpoly':ledger(Mp),'u_correction':ledger(uc),'actual_Mpoly_after_correction':ledger(Mc)}
print(json.dumps(res,indent=2))
Path(__file__).with_name('TOP8_LEDGER.json').write_text(json.dumps(res,indent=2)+'\n')
