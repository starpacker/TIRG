"""Exact double Stein cross-flux scalar, compact rank0/rank2 tensors.
Compatible with parent C residual ordered symmetric tensor convention.
Actual binary r,u,m,g and frozen c,d; ideal Hodge B plus separately tiny Wdiff.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,product,permutations
from math import factorial,prod
import json,sys
P=Path(__file__).parent
m,r,u,*Z=map(F,(P/'PARAM.txt').read_text().split());SS=prod(Z[:3])
W=[(i,j,k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25];ix={q:i for i,q in enumerate(W)};N=len(W);zero=N//2
K=[9*sum(v*v for v in q)for q in W];lam=[m+k for k in K];s=[1/q for q in lam];ell=r-m+u*sum(s)/2
neg=lambda k:N-1-k
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def sort(t):return tuple(sorted(t))
def sd():return defaultdict(F)
@lru_cache(None)
def wp(a,b):
 """Product of two Wick normalized Fourier words, exact cross pairs only."""
 out=sd()
 for n in range(min(len(a),len(b))+1):
  for I in combinations(range(len(a)),n):
   for J in combinations(range(len(b)),n):
    for jj in permutations(J):
     if all(a[i]==neg(b[j])for i,j in zip(I,jj)):
      w=sort(tuple(a[i]for i in range(len(a))if i not in I)+tuple(b[j]for j in range(len(b))if j not in J))
      out[w]+=prod(s[a[i]]for i in I)
 return dict(out)
def load_B(pair):
 rows=[]
 for l in (P/f'HODGE_B{pair}_RATIONAL.txt').read_text().splitlines()[1:]:
  z=list(map(int,l.split()));k,l,n=z[:3];rows.append((k,l,tuple(z[3:3+n]),F(*z[-2:])))
 return rows
def mult(t):return F(factorial(len(t)),prod(factorial(v)for v in Counter(t).values()))
def build_S(root,pair=0):
 coeff=(P/f'A_MIX_ROOT{root}.txt').read_text().splitlines();g=F(float(coeff[0]));cd={int(l.split()[0]):tuple(F(float(x))for x in l.split()[1:])for l in coeff[1:]}
 R=sd();F2=sd();F3=sd();calls=0;HH=sd();JJ=sd()
 @lru_cache(None)
 def D(k):
  a=[]
  for q in range(N):
   if q==zero:continue
   l=ix.get(minus(W[k],W[q]))
   if l is None or l==zero:continue
   c=-2*g*(K[q]-K[k])/(lam[k]+lam[q]+lam[l])
   if c:a.append((q,(l,),c))
  c,d=cd[K[k]]
  a.extend([(zero,(k,),2*(c+d*s[zero])),(zero,sort((zero,zero,k)),2*d)])
  return a
 def T(k):
  c,d=cd[K[k]]
  return [(sort((zero,k)),2*m*c+2*d),(sort((zero,zero,zero,k)),2*m*d)]
 for k,l,w,b in load_B(pair):
  for q,t,c in D(k):
   for h,v in wp(w,t).items():HH[l,q,h]-=b*c*v
  for t,c in T(k):
   for h,v in wp(w,t).items():JJ[l,h]-=b*c*v
 for (l,q,w),c in HH.items():
  if not c:continue
  assert tuple(sum(W[i][j]for i in w)+W[l][j]+W[q][j]for j in range(3))==(0,0,0)
  # Only mixed q=0 uses double Stein. High q uses one Stein residual δν_l H ΔG_q.
  if q==zero:R[sort(w+(l,q))]+=lam[l]*lam[q]*c
  else:
   t=sort(w+(l,));z=-lam[l]*c
   R[sort(t+(q,))]+=z*ell
   for i,k in enumerate(t):
    if k==neg(q):R[t[:i]+t[i+1:]]+=z*ell*s[k]
   F3[t]+=z*u/6
   for i,k in enumerate(t):
    F2[t[:i]+t[i+1:]]+=z*u/2*s[k]
    for j,h in enumerate(t[i+1:],i+1):
     p=plus(plus(W[q],W[k]),W[h]);a=ix.get(p)
     if a is not None:R[sort(t[:i]+t[i+1:j]+t[j+1:]+(a,))]+=z*u*s[k]*s[h]
     for v in range(j+1,len(t)):
      h2=t[v]
      if plus(plus(plus(W[q],W[k]),W[h]),W[h2])==(0,0,0):R[t[:i]+t[i+1:j]+t[j+1:v]+t[v+1:]]+=z*u*s[k]*s[h]*s[h2]
  # Hessian of ΔG in fixed Wick basis.
  if q==neg(l):R[w]+=ell*c
  F2[w]+=u/2*c
  for i,k in enumerate(w):
   p=plus(plus(W[l],W[q]),W[k]);a=ix.get(p)
   if a is not None:R[sort(w[:i]+w[i+1:]+(a,))]+=u*c*s[k]
   for j in range(i+1,len(w)):
    z=w[j]
    if plus(W[l],W[q])==plus(W[neg(k)],W[neg(z)]):R[w[:i]+w[i+1:j]+w[j+1:]]+=u*c*s[k]*s[z]
  calls+=1
 for (l,w),c in JJ.items():
  if c:R[sort(w+(l,))]-=lam[l]*c
 # For empty appended word F2[()] times rank2 sum at total zero is pure chaos2.
 # Parent ordered symmetric F tensor convention and common denominator sqrt(prod S²)=SS.
 out=defaultdict(list)
 for rank,raw in ((0,R),(2,F2),(3,F3)):
  by=defaultdict(dict)
  for w,c in raw.items():
   if c:by[len(w)+rank][w]=c*SS/mult(w)
  for n,f in by.items():out[n].append((rank,f))
 return out,dict(H_terms=len(HH),J_terms=len(JJ),calls=calls,raw0_terms=sum(bool(x)for x in R.values()),raw2_terms=sum(bool(x)for x in F2.values()),Gaussian_mean=str(R[()]))
def dump(out,meta,root):
 j=dict(scope='exact true Gibbs single-high/double-mixed Stein expectation representation S for high Hodge cross, parent ordered symmetric tensor mass normalization; tiny rate bridge separate',root=root,pair=2,actual_binary_parameters=dict(m=str(m),r=str(r),u=str(u)),common_denominator_S=str(SS),metadata=meta,components=[dict(degree=n,rank=g,terms=[list(w)+[str(c.numerator),str(c.denominator)]for w,c in sorted(f.items())])for n,ls in sorted(out.items())for g,f in ls])
 (P/f'CROSS_STEIN_SINGLE_ROOT{root}.json').write_text(json.dumps(j,separators=(',',':'))+'\n');print(root,{k:v for k,v in meta.items()if k!='Gaussian_mean'},'mean',float(F(meta['Gaussian_mean'])),[(n,g,len(f))for n,ls in out.items()for g,f in ls],flush=True)
if __name__=='__main__':
 for root in (int(sys.argv[1]),) if len(sys.argv)>1 else (0,1):
  out,meta=build_S(root);dump(out,meta,root)
