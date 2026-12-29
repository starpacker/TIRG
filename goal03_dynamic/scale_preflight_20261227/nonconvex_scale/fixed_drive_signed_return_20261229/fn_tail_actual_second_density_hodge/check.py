from pathlib import Path
import json,contextlib,io
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import combinations
from math import factorial,isqrt,comb
root=Path(__file__).resolve().parent.parent
src=root/'tirg_actual_score_weighted_residual/check.py';e={'__file__':str(src)}
# execute exact original residual coefficient functions, not its full orbit loop
exec(src.read_text().split('out={};weighted=')[0],e)
W=e['W'];WS=e['WS'];sub=e['sub'];neg=e['neg'];s=e['s'];K=e['K'];c=e['c'];gp=e['gp'];d=e['d'];counts=e['counts']
D=F('9.665')
def sqrtup(x,L=10**10):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
def fourth(x):return sqrtup(sqrtup(x))
def gn(poly):
 w=defaultdict(F)
 for r,v in poly.items():
  if not v:continue
  w[r]+=v
  for i,j in combinations(range(len(r)),2):
   if r[i]==neg(r[j]):w[tuple(x for k,x in enumerate(r)if k not in(i,j))]+=v*s(r[i])
 z=defaultdict(F)
 for r,v in w.items():
  b=v*v
  for k,n in Counter(r).items():b*=factorial(n)*s(k)**n
  z[len(r)]+=b
 return z
poly=defaultdict(F)
for r,v in json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'))['terms']:poly[tuple(map(tuple,r))]+=F(v)
S=gn(poly);S4=fourth(D)*(fourth(F(3))*sqrtup(S[1])+fourth(F(93))*sqrtup(S[3]))
alpha=F(json.load(open(root/'tirg_actual_score_weighted_residual/LEDGER_SHIFT.json'))['shift_exact']);Rconst=d*sum(c(k,(0,0,0))*s(k)for k in W)+alpha
# vector contraction C_p=Σ ∂_{-k}(s_trial) c(k,-p) X_{p-k}; precompute derivatives
G=defaultdict(lambda:defaultdict(F))
for r,v in poly.items():
 for k,n in Counter(r).items():
  rr=list(r);rr.remove(k);G[neg(k)][tuple(rr)]+=n*v
bound=F(0);rb=F(0);joint=F(0);out={}
for p,n in sorted(counts.items()):
 C=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  coeff=c(k,neg(p))
  if not coeff:continue
  for r,v in G[k].items():C[tuple(sorted(r+(l,)))]+=coeff*v
 cv=gn(C);den=K(p)+2+9*sum(map(abs,p))
 bound+=n*sum(cv.values())/den
 rs=gp(p);r4=fourth(D)*((abs(Rconst) if p==(0,0,0) else F(0))+fourth(F(15))*sqrtup(rs[1])+fourth(F(639))*sqrtup(rs[2]));rb+=n*r4*r4/den
 ranks={0:Rconst**2 if p==(0,0,0) else F(0),2:rs[1],4:rs[2]}
 prod_rank=defaultdict(F)
 for n0,ss in S.items():
  for m,rr in ranks.items():
   for r in range(min(n0,m)+1):
    ell=n0+m-2*r
    prod_rank[ell]+=factorial(r)*comb(n0,r)*comb(m,r)*sqrtup(F(factorial(ell),factorial(n0)*factorial(m))*ss*rr)
 joint+=n*sum(z*z for z in prod_rank.values())/den
 out[str(p)]={'contract_chaos_energy':{str(k):float(v)for k,v in cv.items()},'residual_row_L4':float(r4),'odd_charge_floor':den,'count':n}
Ccap=sqrtup(D*bound);Rcap=sqrtup(rb);product=S4*Rcap;jointcap=sqrtup(D*joint);total=Ccap+jointcap
print(json.dumps({'score_trial_chaos':{str(k):float(v)for k,v in S.items()},'score_trial_L4_upper':float(S4),'weighted_contract_upper':float(Ccap),'weighted_R_L4_upper':float(Rcap),'weighted_score_R_L4_upper':float(product),'weighted_score_R_upper':float(jointcap),'remainder_after_gradient_trial_upper':float(total),'exact_upper':str(total),'orbits':out},indent=2))
