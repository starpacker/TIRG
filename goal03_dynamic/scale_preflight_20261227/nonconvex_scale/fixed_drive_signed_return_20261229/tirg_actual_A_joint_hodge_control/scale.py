from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
import contextlib,io,json,sys
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/joint.py'
ratio=sys.argv[-1];sys.argv=[str(src),'--joint',ratio]
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('# Directed decimal guards')[0],e)
M=e['M'];P=e['P'];C=e['C'];DV=e['DV'];iv=e['iv'];energy=e['energy'];inner=e['inner'];dg=e['delta_gamma'];cv=e['crossvec'];nv=e['normvec'];group=e['group'];quartic=e['quartic'];canonical=e['canonical'];PL=e['PL'];PU=e['PU']
def pcombine(*terms):
 p=defaultdict(F)
 for a,pp in terms:
  for r,v in pp.items():p[r]+=a*v
 return p
center0=group(pcombine((F(1,2),inner(M,C)),(F(1,2),cv(dg(M),dg(P)))))
center1=group(pcombine((F(1,2),inner(DV,P)),(-F(1,2),energy(M,P))))
e0=group(nv(dg(P)));e1=group(pcombine((-F(2),inner(C,P))));e2=group(energy(P,P))
keys=set(center0)|set(center1)|set(e0)|set(e1)|set(e2)
bounds={}
for r in keys:
 if not r:bounds[r]=(F(1),F(1))
 elif len(r)==2:bounds[r]=(PL[r[0]],PU[r[0]])
 else:bounds[r]=quartic(canonical(r))
def ev(p):
 lo=hi=F(0)
 for r,v in p.items():
  a,b=bounds[r]
  if v<0:a,b=b,a
  lo+=v*a;hi+=v*b
 return lo,hi
def sqrtup(x,D=10**10):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
best=None
for i in range(50,151):
 t=F(i,100)
 c=ev(pcombine((1,center0),(t,center1)))[1]
 err=ev(pcombine((1,e0),(t,e1),(t*t,e2)))[1]
 up=c+F('23.603')*sqrtup(err)/2
 if best is None or up<best[0]:best=(up,t,c,err)
print(json.dumps({'ratio':ratio,'best':list(map(float,best)),'t_exact':str(best[1])},indent=2))
