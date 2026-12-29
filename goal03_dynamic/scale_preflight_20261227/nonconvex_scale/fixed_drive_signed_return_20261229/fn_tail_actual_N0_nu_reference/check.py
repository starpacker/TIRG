from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations,product
from math import factorial,comb,isqrt
import json
root=Path(__file__).resolve().parent.parent
S0=root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'; C0=root/'fn_tail_actual_second_density_hodge/ETA_C.json'; N0=root/'fn_history_R3_A_r0_peano/TENSOR_N1_ROWS.json'
W=tuple(v for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9);WS=set(W);z0=(0,0,0)
neg=lambda x:tuple(-i for i in x);add=lambda x,y:tuple(a+b for a,b in zip(x,y));sub=lambda x,y:add(x,neg(y));s=lambda x:F(2,18*sum(i*i for i in x)+5)
def charge(r):return tuple(sum(x[i]for x in r)for i in range(3))
def sqrtup(x,L=10**14):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
def nw(r):
 v=F(1)
 for k,n in Counter(r).items():v*=factorial(n)*s(k)**n
 return v
# Ordinary trial to Wick 1+3
S=defaultdict(F)
for r,v in json.load(open(S0))['terms']:
 r=tuple(map(tuple,r));v=F(v);S[r]+=v
 for i,j in combinations(range(len(r)),2):
  if r[i]==neg(r[j]):S[tuple(x for k,x in enumerate(r)if k not in(i,j))]+=v*s(r[i])
C={tuple(map(tuple,r)):F(v)for r,v in json.load(open(C0))['eta_C_Wick_terms']}
def consets(r,need):
 if r==0:
  if need==z0:yield ()
 elif r==1:
  if need in WS:yield (need,)
 elif r==2:
  for x in W:
   y=sub(need,x)
   if y in WS and x<=y:yield (x,y)
 else:raise ValueError(r)
def productcoef(t):
 total=F(0);L=len(t)
 for n,m in product((1,3),repeat=2):
  if (n+m-L)%2:continue
  r=(n+m-L)//2
  if not 0<=r<=min(n,m):continue
  # one partition per distinct target submultiset, ordered source factors
  seen=set()
  for I in combinations(range(L),n-r):
   a=tuple(t[i]for i in I)
   if a in seen:continue
   seen.add(a);b=tuple(t[i]for i in range(L)if i not in I)
   for k in consets(r,neg(charge(a))):
    ak=tuple(sorted(a+k));bk=tuple(sorted(b+tuple(map(neg,k))));v=S.get(ak,F(0))*S.get(bk,F(0))
    if not v:continue
    ca=Counter(a);cb=Counter(b)
    for x,j in Counter(k).items():v*=comb(ca[x]+j,j)*comb(cb[neg(x)]+j,j)*factorial(j)*s(x)**j
    total+=v
 return total
# N stored as orbit TOTAL coefficient, centered Wick, ν trial exactly cubic-invariant.
rows=json.load(open(N0));muS=muC=F(0);rank=defaultdict(F)
for z in rows:
 r=tuple(map(tuple,z['word']));v=F(z['coef']);sp=productcoef(r)/2;cp=C.get(r,F(0));muS+=v*sp*nw(r);muC+=v*cp*nw(r);rank[len(r)]+=v*(sp+cp)*nw(r)
# Norm of N from orbit totals, exact full 48 signed permutations.
from itertools import permutations
rot=list(product(permutations(range(3)),product((-1,1),repeat=3)))
def orb(r):return {tuple(sorted(tuple(sg[j]*k[ix[j]]for j in range(3))for k in r))for ix,sg in rot}
Nnorm=defaultdict(F)
for z in rows:
 r=tuple(map(tuple,z['word']));v=F(z['coef']);Nnorm[len(r)]+=v*v*nw(r)/len(orb(r))
# Norm upper for ν_trial γ-centered by exact product formula and rank orthogonality.
Sn=defaultdict(F);Cn=defaultdict(F)
for r,v in S.items():Sn[len(r)]+=v*v*nw(r)
for r,v in C.items():Cn[len(r)]+=v*v*nw(r)
Vnorm=defaultdict(F)
for n,x in Sn.items():
 for m,y in Sn.items():
  for r in range(min(n,m)+1):
   L=n+m-2*r
   if L:Vnorm[L]+=F(1,2)*factorial(r)*comb(n,r)*comb(m,r)*sqrtup(F(factorial(L),factorial(n)*factorial(m))*x*y)
for L,x in Cn.items():
 if L:Vnorm[L]+=sqrtup(x)
# Product ν_centered N, use orthogonal degree output, rank0 exact known mean.
Pnorm=defaultdict(F)
for n,x in Vnorm.items():
 for m,y2 in Nnorm.items():
  for r in range(min(n,m)+1):
   L=n+m-2*r
   if L:Pnorm[L]+=factorial(r)*comb(n,r)*comb(m,r)*sqrtup(F(factorial(L),factorial(n)*factorial(m))*x*x*y2)
var=sum(x*x for x in Pnorm.values());sd=sqrtup(var);Vsd=sqrtup(sum(v*v for v in Vnorm.values()));Nsd=sqrtup(sum(Nnorm.values()));mu=muS+muC
# actual density chi2 ≤.6181; μ-centering changes ν by ≤sqrt(chi2)*Vsd.
chi=sqrtup(F('.6181'));mean_delta=chi*sd+chi*Vsd*chi*Nsd
out={'mean_score_square':float(muS),'mean_eta_C':float(muC),'mean_total_exact':str(mu),'mean_total':float(mu),'mean_by_rank':{k:float(v)for k,v in rank.items()},'gamma_N_rank_norm_sq':{k:float(v)for k,v in Nnorm.items()},'gamma_N_sd':float(Nsd),'gamma_nu_rank_L2_upper':{k:float(v)for k,v in Vnorm.items()},'gamma_nu_centered_norm_upper':float(Vsd),'gamma_product_rank_L2_upper':{k:float(v)for k,v in Pnorm.items()},'gamma_product_sd_upper':float(sd),'gamma_product_sd_exact_upper':str(sd),'actual_mu_centered_product_mean_transfer_fee_upper':float(mean_delta),'scope':'selected first passive tensor N1 only; no true higher-order dynamics; Gaussian mean exact and variance upper'}
print(json.dumps(out,indent=2))
