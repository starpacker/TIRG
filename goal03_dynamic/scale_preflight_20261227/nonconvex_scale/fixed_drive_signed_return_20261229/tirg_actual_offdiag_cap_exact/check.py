from math import sqrt,pi
from fractions import Fraction as F
import json
import sympy as sp
from itertools import product
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def cross(o,a,b):return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
def hull(points):
 pts=sorted(set(points))
 if len(pts)<=1:return pts
 lo=[];hi=[]
 for p in pts:
  while len(lo)>1 and cross(lo[-2],lo[-1],p)<=0:lo.pop()
  lo.append(p)
 for p in pts[::-1]:
  while len(hi)>1 and cross(hi[-2],hi[-1],p)<=0:hi.pop()
  hi.append(p)
 return lo[:-1]+hi[:-1]
def perimeter(vs):
 h=hull([p for v in vs for p in (v,neg(v))])
 if len(h)<2:return sp.Integer(0)
 return sp.simplify(sum(sp.sqrt(sum(z*z for z in sub(x,y)))for x,y in zip(h,h[1:]+h[:1])))
def cap(j,k,l):
 t=sub(add(j,k),l);u=sub(j,k);v=add(u,l);w=sub(u,l)
 return sp.simplify((2*perimeter([t,v,w])-perimeter([t,v])-perimeter([t,w]))/8) # A_l/pi
a=(1,0);b=(1,1);c=(1,2);d=(2,1);q=(2,2)
pairs={'B_ac':(neg(d),a),'B_bc':(neg(d),b),'A_q_a':(neg(q),a),'A_q_b':(neg(q),b),'A_q_c':(neg(q),c)}
out={}
for name,(j,k) in pairs.items():
 Q=add(j,k);J=sqrt(sum(x*x for x in j));K=sqrt(sum(x*x for x in k))
 # larger j is first in all cases
 A=8;D=21.51/6
 b0=1/(A+D);bp=1/A;d0=min(sqrt(sum(x*x for x in sub(j,k))),sqrt(sum(x*x for x in add(j,k))))
 lower=pi/2*((bp+b0)*(J-K)-(bp-b0)*d0)
 off=D/(A*(A+2*D))
 vals={}
 ls=sorted(set([a,b,c,d,neg(a),neg(b),neg(c),neg(d),(0,0),Q,q,neg(q)]))
 for l in ls:
  if l==Q:continue
  z=cap(j,k,l)
  assert float(z)>=-1e-10
  vals[str(l)]={'A_l_over_pi':str(z),'A_l':float(z)*pi,'relative_fee_coefficient_if_equal_power':float(z)*pi*off/lower if lower>0 else None}
 out[name]={'form_indices':[j,k],'q':Q,'diag_lower_conservative_a8':lower,'offdiag_coefficient':off,'rows':vals}
print(json.dumps(out,indent=2))
