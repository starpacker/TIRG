"""Gaussian shared-source Fourier momentum-block bound for T × integrated P4."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
sys.path.insert(0,str(Path(__file__).parent.parent/'fn_field_L4'))
sys.path.insert(0,str(Path(__file__).parent.parent))
from harmonic_rejection_T import Traw
from mh_weak_B_short_time_selection import K,wickify
from mpmath import iv
iv.dps=45;P=Path(__file__).parent
s=[1/(F(int(k))+F(12,5))for k in K]
T=defaultdict(F)
for t,c in Traw().items():
 for u,w in wickify(t,s).items():T[u]+=c*w
V=defaultdict(F)
for t,c in T.items():V[len(t)]+=c*c*math.prod(s[i]for i in t)*math.prod(math.factorial(k)for k in Counter(t).values())
def I(q):return iv.mpf(q.numerator)/q.denominator
def up(q):return math.nextafter(float(q.b),math.inf)
# C++ long-double guard via exact decimal -> outward interval.
res=json.loads((P/'COMBINED_WICK.json').read_text(),parse_float=F)
from math import factorial,comb
Z=defaultdict(lambda:iv.mpf(0));parts=[]
for r in res['rows']:
 e,m=r['source'],r['noise'];B=[I(x)for x in r['B']]
 for d,v in V.items():
  # For r=0 use exact sym product identity and flattening spectral bound.
  a=iv.sqrt(I(v)*sum(comb(d,j)*comb(e,j)*B[j]for j in range(min(d,e)+1)))
  Z[d+e,m]+=a;parts.append((d,e,m,0,up(a)))
  for k in range(1,min(d,e)+1):
   a=I(F(factorial(k)*comb(d,k)*comb(e,k)))*iv.sqrt(I(F(factorial(d+e-2*k),factorial(d)*factorial(e)))*I(v)*B[k])
   Z[d+e-2*k,m]+=a;parts.append((d,e,m,k,up(a)))
val=iv.sqrt(sum(q*q for q in Z.values()))
out=dict(scope='weighted integrated linear-reference P4 norm, includes first nonlinear mean correction to harmonic gate; actual higher shifts and sextic not included',P4_L2_upper=up(iv.sqrt(sum(I(r['variance'])for r in res['rows']))),T_times_P4_L2_upper=up(val),by_output=[dict(source=k,noise=m,L2_upper=up(v))for(k,m),v in Z.items()],parts=parts)
print({k:v for k,v in out.items()if k not in ('parts','by_output')},flush=True);(P/'COMBINED_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
