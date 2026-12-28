"""Exact degree test of actual projected homogeneous cubic drift. No physical paths."""
from itertools import product
import json
from pathlib import Path
R=3
modes={p for p in product(range(-R,R+1),repeat=3) if sum(i*i for i in p)<=R*R}
a=(1,0,0); b=(1,1,0)
def neg(p):return tuple(-v for v in p)
def add(p,q):return tuple(x+y for x,y in zip(p,q))
def conv(x,y):
 z={}
 for p,u in x.items():
  for q,v in y.items():
   t=add(p,q);z[t]=z.get(t,0)+u*v
 return {p:v for p,v in z.items() if v}
def cubic(x,y,z):return {p:v for p,v in conv(conv(x,y),z).items() if p in modes}
def combine(*args):
 out={}
 for c,x in args:
  for p,u in x.items():out[p]=out.get(p,0)+c*u
 return {p:v for p,v in out.items() if v}
x={a:1,neg(a):1,b:2,neg(b):2}
# N3=-P(phi^3), actual highest term multiplied by u/6.
x1=combine((-1,cubic(x,x,x)))
x2=combine((-3,cubic(x,x,x1)))
x3=combine((-6,cubic(x,x1,x1)),(-3,cubic(x,x,x2)))
def pwr(k):return x.get(k,0)*x.get(neg(k),0)
def d3(k):
 j=neg(k)
 return x3.get(k,0)*x.get(j,0)+3*x2.get(k,0)*x1.get(j,0)+3*x1.get(k,0)*x2.get(j,0)+x.get(k,0)*x3.get(j,0)
top=pwr(a)*d3(b)-pwr(b)*d3(a)
assert top!=0
out={'scope':'deterministic algebraic fixture actual R3 projector; pure passive highest homogeneous drift N3=-P(phi^3), actual multiplier (u/6)^3; not stationary sample or counterexample to signed integration cancellation','n_modes':len(modes),'inputs':{str(k):v for k,v in x.items()},'Sa':pwr(a),'Sb':pwr(b),'N3_cubed_Sa':d3(a),'N3_cubed_Sb':d3(b),'top_S1':top}
Path(__file__).with_name('NEUTRAL_DEGREE10_FIXTURE.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
