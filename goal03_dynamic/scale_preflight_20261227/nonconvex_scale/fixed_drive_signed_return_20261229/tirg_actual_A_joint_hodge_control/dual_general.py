from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import combinations,product
from functools import lru_cache
from math import factorial,isqrt
import contextlib,io,json,sys
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/joint.py'
ratio=sys.argv[-1];sys.argv=[str(src),'--joint',ratio]
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('# exact Gaussian cross checks')[0],e)
W=e['W'];WS=e['WS'];neg=e['neg'];add=e['add'];sub=e['sub'];P=e['P'];s=e['s'];rots=e['rots'];K=e['K']
@lru_cache(None)
def p2(q):
 z=defaultdict(F)
 for k in W:
  l=sub(q,k)
  if l in WS:z[tuple(sorted((k,l)))]+=1
 return z
@lru_cache(None)
def p3(q):
 z=defaultdict(F)
 for k in W:
  for r,v in p2(sub(q,k)).items():z[tuple(sorted((k,)+r))]+=v
 return z
def eps(i,j):
 p=P.get((i,j),F(0));k=neg(add(i,j));z=defaultdict(F)
 if p:
  z[(k,)]+=F(-9,2)*p # 3(r-m)
  for r,v in p3(k).items():z[r]+=p*v/6
 for l in W:
  v=P.get((l,j),F(0))
  if v:
   k=neg(add(l,j))
   for r,u in p2(sub(l,i)).items():z[tuple(sorted((k,)+r))]+=v*u/2
  v=P.get((i,l),F(0))
  if v:
   k=neg(add(i,l))
   for r,u in p2(sub(l,j)).items():z[tuple(sorted((k,)+r))]+=v*u/2
 return z
def gn(p):
 z=defaultdict(F)
 for r,v in p.items():
  z[r]+=v
  if len(r)==3:
   for i,j in combinations(range(3),2):
    if r[i]==neg(r[j]):z[(r[3-i-j],)]+=v*s(r[i])
 y=F(0)
 for r,v in z.items():
  w=F(1)
  for k,n in Counter(r).items():w*=factorial(n)*s(k)**n
  y+=w*v*v
 return y
def rot(k,r):
 ix,sg=r;return tuple(sg[j]*k[ix[j]]for j in range(3))
pending=set((i,j)for i in W for j in W if i<j);out=F(0);count=0
while pending:
 i,j=min(pending);orbit={tuple(sorted((rot(i,r),rot(j,r))))for r in rots};pending-=orbit;count+=1
 q=neg(add(i,j));L=9*sum(map(abs,q))+max(1,max(map(abs,q))+(max(map(abs,q))+1)%2)
 alpha=K(i)+K(j)+2+L
 n=gn(eps(i,j));out+=len(orbit)*n/alpha
def sqrtup(x,D=10**12):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
# Actual cross correction S computed with the existing rigorous degree-four ledger.
C=e['C'];M=e['M'];DV=e['DV'];inner=e['inner'];energy=e['energy'];iv=e['iv']
cross=defaultdict(F)
for p,t in [(inner(DV,P),1),(inner(M,C),1),(energy(M,P),-1)]:
 for r,v in p.items():cross[r]+=t*v
lo,hi=iv(cross)[:2]
dual=out*F('9.665');fee=F('23.603')*sqrtup(dual)
assert hi+fee<0
detdata=None
if F(ratio) in (F('.983'),F('1.055')):
 data=json.load(open(root/'fn_history_R3_A_hidden_q_current/SYMMETRIC.json'));kind='J' if F(ratio)==F('.983') else 'lambda'
 DF=list(map(F,data[kind]['F']['exact']));DG=list(map(F,data[kind]['G']['exact']))
 ratio_upper=(abs(DG[0])/abs(DF[1])) if kind=='J' else DG[1]/DF[0]
 abs_DF=abs(DF[1]) if kind=='J' else DF[0]
 qhi=F(json.load(open(root/'fn_history_R3_odd_source_ritz/LEDGER.json'))['actual_Gram_diag'][0][1])
 det=abs_DF*(-hi-fee)/qhi
 assert ratio_upper<F(ratio) and det>F('.12')
 detdata={'physical_kind':kind,'ratio_upper':float(ratio_upper),'abs_strict_lower':float(det),'direction':'positive' if kind=='J' else 'negative'}
print(json.dumps({'determinant':detdata,'ratio':ratio,'orbits':count,'gauss_weighted_dual_norm_sq':float(out),'true_upper_density':float(dual),
 'actual_cross_correction':[float(lo),float(hi)],'dual_fee_upper':float(fee),'full_cross_interval':[float(lo-fee),float(hi+fee)],
 'directed_negative_guard':hi+fee<0,'exact_negative_upper':str(hi+fee)},indent=2))
