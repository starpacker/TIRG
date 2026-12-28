"""Exact T²-weighted scalar linear field Gaussian moments at one spatial point.
Source c=2.4, independent proposal noise. T translation invariant.
No physical data or simulations.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import factorial
from itertools import combinations
import sys,json,math
sys.path.insert(0,str(Path(__file__).parent.parent/'fn_field_L4'))
sys.path.insert(0,str(Path(__file__).parent.parent))
from harmonic_rejection_T import Traw,h,N,Q,D,nv,T2_tilt
from mh_weak_B_short_time_selection import W,K
from mpmath import iv
iv.dps=45
P=Path(__file__).parent;c=F(12,5);s=[1/(F(int(k))+c)for k in K];raw=Traw()
# Source t-polynomial Wick expansion for T shifted by mean t*s*linear weight.
# For each raw monomial enumerate replacements and all internal pairs exactly.
def shifted(weights):
 f=[z*v for z,v in zip(s,weights)];pol=defaultdict(F)
 def rec(left,remain,p,v):
  if not left:pol[p,tuple(sorted(remain))]+=v;return
  i=left[0];rec(left[1:],remain+(i,),p,v)
  if f[i]:rec(left[1:],remain,p+1,v*f[i])
  for j,k in enumerate(left[1:]):
   if i+k==N-1:rec(left[1:j+1]+left[j+2:],remain,p,v*s[i])
 for t,v in raw.items():rec(t,(),0,v)
 # Real inversion symmetry; exact Wick norm with polynomial mean shift.
 G=defaultdict(dict)
 for (p,t),v in pol.items():
  if v:G[t][p]=v
 out=[F(0)]*9
 for t,co in G.items():
  rev=tuple(sorted(N-1-i for i in t));assert G.get(rev)==co
  n=math.prod(s[i]for i in t)*math.prod(factorial(v)for v in Counter(t).values())
  for a,v in co.items():
   for b,w in co.items():out[a+b]+=n*v*w
 return out
def moment(A,sig,k):
 assert k%2==0
 return sum((a*F(factorial(k),2**((k-j)//2)*factorial((k-j)//2))*sig**((k-j)//2)for j,a in enumerate(A)if j<=k and(k-j)%2==0),F(0))
T2=T2_tilt(s,[F(0)]*N)[0]
def run(name,a,b,ps):
 A=shifted(a);assert A[0]==T2 and all(A[j]==0 for j in (1,3,5,7))
 var=sum(x*x*v for x,v in zip(a,s))+nv*sum(x*x for x in b)
 out={}
 for p in ps:
  m=moment(A,var,p);assert m>=0
  out[str(p)]=[m.numerator,m.denominator]
 print(name,'var',float(var),'p8 weighted norm',(float(moment(A,var,8)/T2))**.125,flush=True)
 return dict(var=[var.numerator,var.denominator],moment=out)
one=[F(1)]*N;zero=[F(0)]*N;Qf=list(map(F,Q));df=[-h*q for q in Qf]
ps=list(range(2,37,2))
fields={'x':(one,zero),'y_l':(D,one),'delta_l':(df,one),'Qx':(Qf,zero),'Qy_l':([q*d for q,d in zip(Qf,D)],Qf),'Qdelta_l':([q*d for q,d in zip(Qf,df)],Qf),'Q2y_l':([q*q*d for q,d in zip(Qf,D)],[q*q for q in Qf])}
res={k:run(k,a,b,ps)for k,(a,b)in fields.items()}
out=dict(scope='strict exact T²-weighted linear-field even scalar moments; source c=2.4',T2=[T2.numerator,T2.denominator],fields=res)
(P/'WEIGHTED_SCALAR.json').write_text(json.dumps(out,indent=2)+'\n')
