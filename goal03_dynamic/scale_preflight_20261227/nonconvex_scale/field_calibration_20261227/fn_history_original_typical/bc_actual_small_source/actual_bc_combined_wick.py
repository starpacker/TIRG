"""Exact ORIGINAL R3 stationary M_bc source Q with outer density ratio bound.
Reference Gaussian q=K+2.974, mean .824; no physical integrations or old graph sweeps."""
from itertools import product,permutations
from collections import defaultdict,Counter
from functools import lru_cache
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json,decimal
R=3; zero=(0,0,0); W=tuple(p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R); WS=set(W)
neg=lambda p:tuple(-x for x in p);sub=lambda p,q:tuple(x-y for x,y in zip(p,q))
K=lambda p:9*sum(x*x for x in p)
m=F('2.974');mean=F('.824');g=F('.02')
q=lambda p:F(K(p))+m
S=lambda p:1/q(p)
trace=sum(S(k)for k in W); e1=m-1-(mean**2+trace)/2
wr=lambda x:tuple(sorted(x))
@lru_cache(None)
def wickprod(A,B):
 if not A:return ((B,F(1)),)
 p=A[0];a=A[1:];out=defaultdict(F)
 for w,c in wickprod(a,B):out[wr((p,)+w)]+=c
 for j,q_ in enumerate(B):
  if q_==neg(p):
   for w,c in wickprod(a,B[:j]+B[j+1:]):out[w]+=S(p)*c
 return tuple((w,c)for w,c in out.items()if c)
def lin(*terms):
 out=defaultdict(F)
 for w,p in terms:
  for k,v in p.items():out[k]+=w*v
 return {k:v for k,v in out.items()if v}
@lru_cache(None)
def f_res(k):
 assert k!=zero
 out=defaultdict(F);out[(k,)]+=e1
 for p in W:
  r=sub(k,p)
  if r in WS:out[wr((p,r))]+=g*F(K(p)+K(r)-K(k),2)-mean/2
 for p in W:
  for r in W:
   s=sub(sub(k,p),r)
   if s in WS:out[wr((p,r,s))]-=F(1,6)
 return dict(out)
def times_word(word,pol):
 out=defaultdict(F)
 for k,v in pol.items():
  for kk,c in wickprod(word,k):out[kk]+=v*c
 return dict(out)
def A(k):
 return lin((F(1,2),times_word((neg(k),),f_res(k))),(F(1,2),times_word((k,),f_res(neg(k)))))
b=(1,1,0);c=(1,2,0)
fb=wr((b,neg(b)));fc=wr((c,neg(c)))
AB=times_word(fb,A(c));BA=times_word(fc,A(b))
Q=lin((2*q(b)/(q(b)+q(c)),AB),(-2*q(c)/(q(b)+q(c)),BA))
assert all(Q.get(wr(neg(x) for x in k))==v for k,v in Q.items())
def norm2(P):
 by=defaultdict(F)
 for word,c_ in P.items():
  if not word:continue
  f=F(1)
  for p,n in Counter(word).items():f*=factorial(n)*S(p)**n
  by[len(word)]+=c_**2*f
 return sum(by.values(),F(0)),by
vm,by=norm2(Q);mu=Q.get((),F(0))
def sqrt_upper(x,den=10**22):
 n=isqrt((x*den**2)//1);return F(n+(F(n,den)**2<x),den)
sigma=F('.425191722737234100')
fee=sigma*sqrt_upper(vm)
def ff(x):return str(x.numerator)+'/'+str(x.denominator)
def fl(x):return str(decimal.Decimal(x.numerator)/decimal.Decimal(x.denominator))
decimal.getcontext().prec=28
# Actual ρ and reference γ both cubic signed-permutation invariant. Mean exactly retained.
maps=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  maps.append({k:tuple(signs[i]*k[perm[i]] for i in range(3))for k in W})
Qavg=defaultdict(F)
for mapp in maps:
 for k,v in Q.items():Qavg[wr(mapp[x]for x in k)]+=v/F(len(maps))
Qavg={k:v for k,v in Qavg.items()if v}
vm_avg,by_avg=norm2(Qavg);mu_avg=Qavg.get((),F(0))
assert mu_avg==mu and vm_avg<=vm
fee_avg=sigma*sqrt_upper(vm_avg)
out={"scope":"actual stationary M_bc polynomial, reference Gaussian exact Wick, conditional on original density L2 sigma certificate; not physical paths","n_terms":len(Q),"mean":ff(mu),"mean_decimal":fl(mu),"centered_norm_squared":ff(vm),"centered_norm_upper":fl(sqrt_upper(vm)),"rank_energy_decimal":{str(k):fl(v)for k,v in by.items()},"sigma":str(sigma),"M_lower":fl(mu-fee),"M_upper":fl(mu+fee),"Fprime_abs_upper":fl(2*max(abs(mu-fee),abs(mu+fee))),"h_Fprime_abs_upper":fl(F(1,250)*2*max(abs(mu-fee),abs(mu+fee))),"cubic_average":{"n_terms":len(Qavg),"mean":ff(mu_avg),"norm_upper":fl(sqrt_upper(vm_avg)),"rank_energy_decimal":{str(k):fl(v)for k,v in by_avg.items()},"M_abs_upper":fl(fee_avg),"Fprime_abs_upper":fl(2*fee_avg),"h_Fprime_abs_upper":fl(F(1,250)*2*fee_avg)}}
print(json.dumps(out,indent=2))
(Path(__file__).parent/'ACTUAL_BC_COMBINED_WICK_BUDGET.json').write_text(json.dumps(out,indent=2)+'\n')
