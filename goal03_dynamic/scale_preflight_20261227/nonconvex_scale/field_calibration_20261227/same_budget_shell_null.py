"""Exact geometry + Gaussian stationary first-order diagnostic.
Controls only; no actual physical acquisition or frozen camera replacement.
"""
from itertools import permutations,product
from fractions import Fraction as F
from math import exp,expm1
import json
from pathlib import Path
A=((1,0,0),(1,1,0),(-2,-1,0)) # signed triad equivalent to actual B
E=((1,1,0),(-1,0,1),(0,-1,-1))
def k2(q):return sum(x*x for x in q)
def transforms():
 for perm in permutations(range(3)):
  for sig in product((-1,1),repeat=3):
   yield lambda q,perm=perm,sig=sig:tuple(sig[i]*q[perm[i]] for i in range(3))
def shell(qs,mass=F(6547816333015511,2251799813685248)):
 assert tuple(sum(q[j]for q in qs)for j in range(3))==(0,0,0)
 K=[9*k2(q)for q in qs];lam=[F(k)+mass for k in K]
 c=[F(sum(K)-2*k,2)for k in K]
 bar=sum(a*b for a,b in zip(lam,c))/sum(lam)
 v=[z-bar for z in c]
 assert sum(a*b for a,b in zip(lam,v))==0
 rota=set()
 for T in transforms():
  q=tuple(T(x)for x in qs)
  if set(q)==set(qs):rota.add(tuple(qs.index(x)for x in q))
 # analytic infinitesimal score in pair f = X_i, h=bar X_j bar X_l.
 # Up to positive normal-order factors, sign is v_i, stationary OU Duhamel
 # multiplier strictly positive at all t>0.
 lag=[]
 for i in range(3):
  B=sum(lam)-lam[i];aa=float(lam[i]);bb=float(B)
  a=[]
  for t in (.0001,.004,.02,0.1):
   k= t*exp(-aa*t) if aa==bb else exp(-aa*t)*(-expm1(-(bb-aa)*t))/(bb-aa)
   assert k>0
   a.append(dict(t=t,duhamel_positive=k,signed_component=float(v[i])*k))
  lag.append(a)
 return dict(qs=qs,K=K,lambda_values=list(map(str,lam)),curl_coeff=list(map(str,v)),symmetry_permutations=sorted(rota),lag_diagnostic=lag)
a=shell(A);e=shell(E);assert len(e['symmetry_permutations'])==6 and set(e['curl_coeff'])=={'0'}
assert any(F(x)!=0 for x in a['curl_coeff'])
out=dict(scope="same-budget signed triad geometry, Gaussian first-order control only; equilateral candidate not frozen, no proof of actual interacting scale exponent",B_actual_equivalent=a,E_candidate=e)
Path('SAME_BUDGET_SHELL_NULL.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
