from pathlib import Path
import contextlib,io,json
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,combinations_with_replacement
src=Path(__file__).with_name('check.py');e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text(),e)
W=e['W'];WS=e['WS'];z0=e['z0'];charge=e['charge'];neg=e['neg'];productcoef=e['productcoef'];nw=e['nw'];S=e['S'];C=e['C'];Sn=e['Sn'];Nnorm=e['Nnorm'];sqrtup=e['sqrtup']
# use helpers from product_first without executing loop
u={'__file__':str(Path(__file__).with_name('product_first.py'))}
with contextlib.redirect_stdout(io.StringIO()):exec(Path(u['__file__']).read_text().split('acc=defaultdict')[0],u)
contraction=u['contraction'];V=defaultdict(F);vv=defaultdict(F)
for k in W:
 r=tuple(sorted((k,neg(k))))
 if r in V:continue
 V[r]=productcoef(r)/2+C.get(r,F(0));vv[2]+=V[r]**2*nw(r)
for a,b,c in combinations_with_replacement(W,3):
 d=neg(charge((a,b,c)))
 if d not in WS or d<c:continue
 r=(a,b,c,d);V[r]=productcoef(r)/2+C.get(r,F(0));vv[4]+=V[r]**2*nw(r)
# exact rank6 norm from s3⊗s3 (uncontracted symmetry identity)
top=Sn[3]**2
for r in range(1,4):
 b=contraction(S,S,3,3,r);top+=sum(x*x*nw(a)*nw(c)for (a,c),x in b.items())
vv[6]=top/4
from math import factorial,comb
R=defaultdict(F)
for n,x in vv.items():
 for m,y in Nnorm.items():
  for r in range(min(n,m)+1):
   l=n+m-2*r
   if l:R[l]+=factorial(r)*comb(n,r)*comb(m,r)*sqrtup(F(factorial(l),factorial(n)*factorial(m))*x*y)
print(json.dumps({'gamma_centered_nu_exact_rank_norm_sq':{k:float(v)for k,v in vv.items()},'gamma_centered_nu_norm_upper':float(sqrtup(sum(vv.values()))),'gamma_product_rank_upper':{k:float(v)for k,v in R.items()},'gamma_product_sd_upper':float(sqrtup(sum(v*v for v in R.values())))},indent=2))
