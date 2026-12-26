"""Zero-mode score and nuisance translation gauge in original physical centered coordinates."""
from pathlib import Path
import sys,json,time
from fractions import Fraction as F
from math import comb,factorial as fac
from collections import Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mass_score_response'))
from form_moments import fh,hd,S,O,multi,wc,total,canonical,add,moments
from forms import fmt,ur
def zero_moments():
 B=[[Counter()for _ in range(d+1)]for d in range(5)];E=Counter()
 R=[[Counter()for _ in range(d+1)]for d in range(5)];RE=Counter()
 for W,size in fh.reps():
  if O not in W:continue
  H=list(W);H.remove(O);H=tuple(H);d=len(H)
  C=hd.e0 if d==0 else hd.e1 if d==1 else hd.g(O,*H)if d==2 else F(-1,6)if d==3 else F()
  PS=fh.P(O,H)+S[W]
  G=C+PS-(hd.q[O]if H==(O,)else F())
  add(B,E,d,H,G*fac(d)/multi(H),size)
  # g F0−U0+P0+S0, discard invariant constant; active radial J_i from symmetric gradient kernel.
  if d>0:
   z=PS
   if d==2:
    J=hd.g(O,*H)+F('.824')/2
    z+=J
   add(R,RE,d,H,z*fac(d)/multi(H),size)
 return dict(score= moments(B,E,'zero-mode stationary score polynomial −q0 y0+G0'),residual= moments(R,RE,'centered polynomial part gF0−v0, excluding unknown s0'))
def drift(c):
 B=[[Counter()for _ in range(d+1)]for d in range(3)];E=Counter()
 q=hd.q;b=F('.824')
 for W,size in fh.reps():
  d=len(W)-1
  if d>2:continue
  for u in set(W):
   H=list(W);H.remove(u);H=tuple(H)
   z=(-b-c*(1+(b*b+sum(1/x for x in q.values()))/2)) if d==0 else (-1-c*b)if d==1 else -c/2
   add(B,E,d,H,z*fac(d)/multi(H),size)
 # exact 2nd/4th only
 from form_moments import U
 import mass,four
 H=[[{p:F(z,U*mass.orbits(p)*comb(d,l))for p,z in row.items()}for l,row in enumerate(level)]for d,level in enumerate(B)]
 N={p:mass.orbits(p)for level in H for row in level for p in row}
 M=four.fourth(H,N)
 return fmt(ur(sum(E.values())+F('.4251917227372341')*ur(sum(M[1:]))))
if __name__=='__main__':
 out=zero_moments()
 b=F('.824');trace=sum(1/x for x in hd.q.values())
 cs=[F(-j,50)for j in range(0,26)]+[-b/hd.q[O],-b/(1+b*b/2+trace/2)]
 out['drift']=[{'cprime':str(c),'L2':drift(c)}for c in cs]
 (here/'gauge_moments.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2),flush=True)
