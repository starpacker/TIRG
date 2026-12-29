"""First-order chosen curve: exact low chaos component of true generator residual.
A lower on Gaussian comparator norm only, not physical residual or proof impossible."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import isqrt
import json
root=Path(__file__).resolve().parent
src=root/'first_source.py';e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
W=e['W'];WS=e['WS'];G=e['G'];a=e['a'];s=e['s'];d=e['d'];add=e['add'];sub=e['sub'];neg=e['neg'];Dword=e['Dword'];Dk=e['Dk'];norm=e['norm'];lam=e['lam'];wigprod=e['wigprod'];expiv=e['expiv'];mid=e['midpoint']
D=Dword(G)
# exact rank<=3 projection of Dword, input rank1 or3 only.
def low(w):
 if len(w)==1:return dict(Dk(w[0]))
 assert len(w)==3;z=defaultdict(F)
 for i,k in enumerate(w):
  r0=w[:i]+w[i+1:]
  # D linear part ordinary Wick product incl contractions
  for v,c in wigprod((k,),r0):z[v]+=d*c
  # D cubic times quadratic: precisely one and two cross contractions
  for j,l in [(r0[0],r0[1]),(r0[1],r0[0])]:
   for p in W:
    q=sub(add(k,j),p)
    if q in WS:z[tuple(sorted((p,q,l)))]+=s(j)/2
  p=add(add(k,r0[0]),r0[1])
  if p in WS:z[(p,)]+=s(r0[0])*s(r0[1])
 return {w:v for w,v in z.items()if v}
# Verify independent full original D action on a few representatives, no physics.
for w in list(D)[:3]+list(D)[-3:]:
 assert low(w)=={z:v for z,v in Dword(w).items()if len(z)<=3}
def sqrtlo(x,D=10**14):return F(isqrt(x.numerator*D*D//x.denominator),D)
def sqrtup(x,D=10**14):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
out={}
for t in [F(1,250),F(2,250),F(4,250)]:
 p=defaultdict(F);err=defaultdict(F)
 for w,v in D.items():
  x=lam(w);y=lam(G);u=expiv(-t*x);z=expiv(-t*y)
  if x==y:iv=(-t*u[1],-t*u[0])
  else:iv=tuple(sorted(((u[0]-z[1])/(x-y),(u[1]-z[0])/(x-y))))
  # first derivative P_t^1 coefficient (e^-xt−e^-yt)/(x−y).
  m=mid(iv);er=(iv[1]-iv[0])/2
  for k,c in low(w).items():p[k]+=v*c*m;err[k]+=abs(v*c)*er
 ns=defaultdict(F);es=F(0)
 for k,v in p.items():
  if k:ns[len(k)-1]+=v*v*norm(k)*lam(k)
 for k,v in err.items():
  if k:es+=v*v*norm(k)*lam(k)
 # full dD P1 G includes rank4 derivative, orthogonal in gamma, so low component gives lower.
 L=max(F(0),sqrtlo(sum(ns.values()))-sqrtup(es))
 out[str(t)]={'gamma_gradient_residual_low_rank_lower':float(L),'exact_lower':str(L),'coeff_rounding_error_upper':float(sqrtup(es)),'ranks_sq':{n:float(v)for n,v in ns.items()}}
print(json.dumps({'scope':'lower bound on Gaussian L2 norm of true-generator residual for first-order comparator G curve, NOT actual mu lower; shows comparator-density upper route cannot meet epsilonY target with this curve','result':out},indent=2))
