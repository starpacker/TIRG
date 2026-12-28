"""Exact Gaussian reference bare physical A static weak second-order coefficient
in true Gaussian Hodge split (g,H centered), every neutral 2|2 partition.
Source-only mathematical benchmark, not actual interacting Gibbs or drive."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement,combinations,permutations
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,prod
from pathlib import Path
import json
P=Path(__file__).parent
W=[w for w in product(range(-5,6),repeat=3)if sum(x*x for x in w)<=25];ix={w:i for i,w in enumerate(W)};N=len(W);z=N//2;neg=lambda k:N-1-k
K=[9*sum(x*x for x in w)for w in W];m=F(6547816333015511,2251799813685248);L=[m+k for k in K];s=[1/l for l in L]
g=F((P/'fn_field_R5_primal/A_MIX_ROOT0.txt').read_text().splitlines()[0]);H=F(float(-7.704731877169397));H_eff=H+g*sum(K[i]*s[i]for i in range(N));add=lambda a,b:tuple(x+y for x,y in zip(a,b));sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
@lru_cache(None)
def cbar(t):
 assert len(t)==3 and tuple(sum(W[i][j]for i in t)for j in range(3))==(0,0,0)
 tot=sum(K[i]for i in t);return sum(L[i]*F(tot-2*K[i],2)for i in t)/sum(L[i]for i in t)
@lru_cache(None)
def chi(t):
 if len(t)==1:return H_eff if t==(z,) else F(0)
 if len(t)!=3:return F(0)
 return g*cbar(t)*F(2,prod(factorial(v)for v in Counter(t).values()))
def multmass(t):return prod(s[k]**v*factorial(v)for k,v in Counter(t).items())
@lru_cache(None)
def wick(t):
 if not t:return {():F(1)}
 p=t[0];o=defaultdict(F)
 for q,v in wick(t[1:]).items():o[tuple(sorted((p,)+q))]+=v
 for j,q in enumerate(t[1:],1):
  if q==neg(p):
   for k,v in wick(t[1:j]+t[j+1:]).items():o[k]+=s[p]*v
 return {k:v for k,v in o.items()if v}
@lru_cache(None)
def wp(a,b):
 o=defaultdict(F)
 # product of normal-order polynomials, cross contractions only
 for n in range(min(len(a),len(b))+1):
  for ii in combinations(range(len(a)),n):
   for jj0 in combinations(range(len(b)),n):
    for jj in permutations(jj0):
     if any(a[i]!=neg(b[j])for i,j in zip(ii,jj)):continue
     w=tuple(sorted(tuple(a[i]for i in range(len(a))if i not in ii)+tuple(b[j]for j in range(len(b))if j not in jj)))
     o[w]+=prod(s[a[i]]for i in ii)
 return {w:v for w,v in o.items()if v}
def Wsol(f,h):
 # covector W=f ∂h; δν W=Σ λ_k :X_k W_k:
 W0=defaultdict(lambda:defaultdict(F))
 for k,n in Counter(h).items():
  t=list(h);t.remove(k)
  for w,v in wick(tuple(sorted(f+tuple(t)))).items():W0[k][w]+=n*v
 div=defaultdict(F)
 for k,D in W0.items():
  for t,c in D.items():div[tuple(sorted(t+(k,)))]+=L[k]*c
 for t,c in div.items():
  if not c:continue
  coeff=c/sum(L[i]for i in t)
  for k,n in Counter(t).items():
   t0=list(t);t0.remove(k);W0[k][tuple(t0)]-=coeff*n
 new=defaultdict(F)
 for k,D in W0.items():
  for t,c in D.items():new[tuple(sorted(t+(k,)))]+=L[k]*c
 assert all(c==0 for c in new.values())
 return {k:{t:c for t,c in D.items()if c}for k,D in W0.items()if any(D.values())}
@lru_cache(None)
def V(k):
 T=defaultdict(F)
 for q in range(N):
  l=ix.get(sub(W[k],W[q]))
  if l is None:continue
  t=tuple(sorted((neg(k),q,l)));cp=F(K[q]+K[l]-K[k],2);v=g*(cp-cbar(t))
  if v:T[tuple(sorted((q,l)))]+=v
 return dict(T)
def get(f,h):
 W0=Wsol(f,h);score=defaultdict(F);terms=0
 for k,D in W0.items():
  for a,u in D.items():
   for b,v in V(k).items():
    for t,w in wp(a,b).items():
     if len(t) not in (1,3):continue
     assert tuple(sum(W[p][j]for p in t)for j in range(3))==(0,0,0)
     score[len(t)]+=u*v*w*chi(tuple(sorted(neg(p)for p in t)))*multmass(t);terms+=1
 return sum(score.values()),score,terms
def main():
 A=[ix[v]for v in [(1,0,0),(1,1,0),(1,2,0)]];ids=sorted(A+[neg(k)for k in A]);pairs=list(combinations_with_replacement(ids,2));rows=[]
 for i,f in enumerate(pairs):
  for h in pairs[i+1:]:
   if add(add(W[f[0]],W[f[1]]),add(W[h[0]],W[h[1]]))!=(0,0,0):continue
   v,d,n=get(f,h);rev,_,_=get(h,f);assert v==-rev
   rows.append(dict(f=[W[q]for q in f],h=[W[q]for q in h],half_static_epsilon2_exact=str(v),value=float(v),chi_linear=float(d[1]),chi_cubic=float(d[3]),contractions=n));print(rows[-1]['f'],rows[-1]['h'],float(v),flush=True)
 (P/'PHYSICAL_A_GAUSSIAN_STATIC_SECOND.json').write_text(json.dumps(dict(scope='same frozen A neutral quartic partitions, exact Gaussian passive reference bare physical β and true Gaussian-Hodge mixed static epsilon². No actual quartic Gibbs transfer or finite lag.',rows=rows,nonzero_count=sum(F(x['half_static_epsilon2_exact'])!=0 for x in rows)),indent=2)+'\n')
if __name__=='__main__':main()
