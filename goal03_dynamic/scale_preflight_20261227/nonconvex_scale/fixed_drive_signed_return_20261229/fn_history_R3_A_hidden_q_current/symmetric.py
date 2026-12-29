# actual symmetric stationary-conjugated weak perturbation D_J=As_J/2
# pairing against X_q and endpoints F/G exactly via stationary score eq.
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import contextlib,io,json,hashlib
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],e)
W=e['W'];WS=e['WS'];neg=e['neg'];sub=e['sub'];PL=e['PL'];PU=e['PU'];quartic=e['quartic'];canonical=e['canonical']
K=lambda k:9*sum(x*x for x in k)
q=(2,2,0);a=(1,0,0);b=(1,1,0);c=(1,2,0)
# V_J=(-2 P phi K phi); V_lambda=-beta−V_J, sym coeff -(K_p+K_l)-(-?) beta coefficient -9 p·l,
# V_lambda=9 p·l + K_p+K_l; conservative gradient.
def coeff(k,l,kind):
 if kind=='J':return -(K(k)+K(l))
 return 9*sum(x*y for x,y in zip(k,l))+K(k)+K(l)
def iv(poly):
 lo=hi=F(0)
 for r,v in poly.items():
  if not v:continue
  l,h=quartic(canonical(r))
  lo+=v*(l if v>=0 else h);hi+=v*(h if v>=0 else l)
 assert lo<=hi
 return lo,hi
def source(p,l,kind):
 z=defaultdict(F);roots=(neg(q),p,l)
 for i,k in enumerate(roots):
  rem=roots[:i]+roots[i+1:]
  for v in W:
   w=sub(k,v)
   if w in WS:z[tuple(sorted(rem+(v,w)))]+=F(coeff(v,w,kind),2)
 return iv(z)
out={}
for kind in ('J','lambda'):
 out[kind]={}
 for name,p,l in [('F',a,c),('G',b,b)]:
  z=source(p,l,kind);out[kind][name]={'D_q_interval':[float(x)for x in z],'exact':[str(x)for x in z]}
print(json.dumps(out,indent=2))
