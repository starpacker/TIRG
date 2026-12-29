from pathlib import Path
import contextlib,io,json
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import combinations,product
from math import factorial,comb
src=Path(__file__).with_name('check.py');e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text(),e)
S=e['S'];rows=e['rows'];orb=e['orb'];nw=e['nw'];s=e['s'];neg=e['neg'];sqrtup=e['sqrtup'];C=e['C'];Sn=e['Sn'];Nnorm=e['Nnorm'];Cn=e['Cn']
N=defaultdict(F)
for z in rows:
 r=tuple(map(tuple,z['word']));v=F(z['coef']);images=orb(r)
 for w in images:N[w]+=v/len(images)
# Wick product contraction split: map retained external group A,B with contracted multiset k.
def index(poly,n,r):
 idx=defaultdict(list)
 for w,v in poly.items():
  if len(w)!=n or not v:continue
  seen=set();cnt=Counter(w)
  for I in combinations(range(n),r):
   k=tuple(w[i]for i in I)
   if k in seen:continue
   seen.add(k);a=tuple(w[i]for i in range(n)if i not in I);fac=v
   for p,m in Counter(k).items():fac*=comb(cnt[p],m)
   idx[k].append((a,fac))
 return idx
def contraction(P,Q,n,m,r):
 ip=index(P,n,r);iq=index(Q,m,r);b=defaultdict(F)
 for k,L in ip.items():
  K=tuple(sorted(map(neg,k)));R=iq.get(K,())
  if not R:continue
  w=nw(k)
  for a,x in L:
   for c,y in R:b[(a,c)]+=w*x*y
 return b
# exact per rank of s*N. For uncontracted, sym product norm² = sum over r of unsym external contraction coefficient norm² (proved tensor identity).
# shared ranks from different n,m,r use exact coefficient merge where feasible; uncontracted degree7 kept norm formula.
acc=defaultdict(lambda:defaultdict(F));topnorm=F(0)
for n,m in product((1,3),(2,4)):
 # use exact uncontracted norm for each pair; if n+m=7 only that pair, otherwise enumerate small r=0 explicitly for aggregate lower rank
 symnorm=Sn[n]*Nnorm[m]
 for r in range(1,min(n,m)+1):
  b=contraction(S,N,n,m,r)
  symnorm+=sum(v*v*nw(a)*nw(c)for (a,c),v in b.items())
  for (a,c),v in b.items():acc[n+m-2*r][tuple(sorted(a+c))]+=v
 if n+m==7:topnorm=symnorm
 else:
  # n=1 has single term, m=2 small; n=3,m=2 small, exact uncontracted
  for a,v in S.items():
   if len(a)!=n:continue
   for c,w in N.items():
    if len(c)==m:acc[n+m][tuple(sorted(a+c))]+=v*w
 print('pair',n,m,'uncontracted norm',float(symnorm),flush=True)
# Independent exact mean: E[s*(sN)] via matching rank 1 and 3.
mean_cross=sum(v*acc[len(w)].get(tuple(sorted(map(neg,w))),F(0))*nw(w)for w,v in S.items())/2
assert mean_cross==e['muS']
print('independent score-square mean exact guard',str(mean_cross),flush=True)
norms={L:sum(v*v*nw(w)for w,v in z.items())for L,z in acc.items()};norms[7]=topnorm
# For s²N, multiply s by known rank norms of sN with orthogonal product formula; 1/2 factor. eta_C*N separately bound generic.
R=defaultdict(F)
for n,x in Sn.items():
 for m,y in norms.items():
  for r in range(min(n,m)+1):
   l=n+m-2*r
   if l:R[l]+=F(1,2)*factorial(r)*comb(n,r)*comb(m,r)*sqrtup(F(factorial(l),factorial(n)*factorial(m))*x*y)
for n,x in Cn.items():
 for m,y in Nnorm.items():
  for r in range(min(n,m)+1):
   l=n+m-2*r
   if l:R[l]+=factorial(r)*comb(n,r)*comb(m,r)*sqrtup(F(factorial(l),factorial(n)*factorial(m))*x*y)
# gamma-centered ν uses subtract .5 Eγs² N (eta_C centered)
for n,y in Nnorm.items():R[n]+=F(1,2)*sum(Sn.values())*sqrtup(y)
print(json.dumps({'exact_s_times_N_rank_norm_sq':{k:float(v)for k,v in norms.items()},'gamma_centered_nuN_product_rank_upper':{k:float(v)for k,v in R.items()},'gamma_centered_nuN_sd_upper':float(sqrtup(sum(v*v for v in R.values())))},indent=2))
