from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import contextlib,io,json,hashlib
root=Path(__file__).resolve().parent.parent
src=Path(__file__).with_name('check.py');e={'__file__':str(src)}
exec(src.read_text().split('out={};weighted=')[0],e)
W=e['W'];WS=e['WS'];neg=e['neg'];sub=e['sub'];s=e['s'];a=e['a'];K=e['K'];c=e['c']
raw=defaultdict(lambda:defaultdict(F))
for p in W:
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  coeff=a(k)*c(k,neg(p))
  r=tuple(sorted((k,l)))
  raw[p][r]+=-K(k)-K(l)-coeff
  if l==neg(k):raw[p][()]+=coeff*s(k)
score=defaultdict(F)
for p,poly in raw.items():
 for r,v in poly.items():score[tuple(sorted(r+(neg(p),)))]+=v/(len(r)+1)
# verify gradient of cubic/linear trial exactly equals V_J−delta_gamma M
for p in W:
 pp=defaultdict(F)
 for r,v in score.items():
  n=r.count(neg(p))
  if n:
   x=list(r);x.remove(neg(p));pp[tuple(x)]+=n*v
 assert {r:v for r,v in pp.items()if v}=={r:v for r,v in raw[p].items()if v}
alpha=F(json.load(open(Path(__file__).with_name('LEDGER_SHIFT.json')))['shift_exact'])
score[((0,0,0),)]+=alpha
# physical shifted V=beta−42(e0+phi²/2) = −VJ−grad W_lambda−42 grad ∂0 U
# total trial = −s_J_trial−int phi|grad phi|²−42X0−7∫phi³.
physical=defaultdict(F,{r:-v for r,v in score.items()})
physical[((0,0,0),)]-=42
for i in W:
 for j in W:
  k=neg(e['add'](i,j))
  if k in WS:
   physical[tuple(sorted((i,j,k)))]+=9*sum(x*y for x,y in zip(j,k))-7
out={'formula':'physical shifted score trial = −(Gaussian J score + α X0)−∫phi|grad phi|²−42X0−7∫phi³',
 'gaussian_J_gradient_exact_guard':True,'actual_score_L2_error_upper':2.2554538856,
 'terms':[[[list(x)for x in r],str(v)]for r,v in sorted(physical.items())if v]}
print(json.dumps(out,separators=(',',':')))
