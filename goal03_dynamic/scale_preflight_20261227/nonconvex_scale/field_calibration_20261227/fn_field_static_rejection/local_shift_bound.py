"""Actual y mean shift of T-weighted local quartic gate, Gaussian source tensor.
Uses same exact frequency convolution/flattening operator as four-step dual shift.
"""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from mpmath import iv
iv.dps=45;P=Path(__file__).parent
sys.path.insert(0,str(P.parent))
from mh_augmented_direction_covariance import W,K
s=[1/(F(int(k))+F(12,5))for k in K];h=F(1,1000);modes=[tuple(map(int,k))for k in W];ms=set(modes)
def I(q):return iv.mpf(q.numerator)/q.denominator
def up(z):return math.nextafter(float(z.b),math.inf)
def add(p,q):return tuple(x+y for x,y in zip(p,q))
def sub(p,q):return tuple(x-y for x,y in zip(p,q))
S={p:v for p,v in zip(modes,s)};cs=[{(0,0,0):F(1)}]
for j in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in S.items():C[add(p,q)]+=v*w
 cs.append(C)
sig=iv.sqrt(I(2*h));Op={}
for g in (1,3):
 coef=I(h*sum(s)/2 if g==1 else h/6)/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if sub(p,q)in ms),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def subst(A):
 Z=defaultdict(lambda:iv.mpf(0))
 for (d,H),v in A.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    c=I(F(H*math.factorial(r)*math.comb(d,r)*math.comb(g,r)))*iv.sqrt(I(F(math.factorial(j)*math.factorial(H-1),math.factorial(d)*math.factorial(H))))
    Z[j,H-1]+=v*c*Op[g,r]
 return Z
A={(r['source'],r['noise']):iv.mpf(str(math.nextafter(r['L2_upper'],math.inf)))for r in json.loads((P/'P_LOCAL_BOUND.json').read_text())['by_output']}
R=defaultdict(lambda:iv.mpf(0));parts=[]
for j in range(1,5):
 A={k:v/j for k,v in subst(A).items()}
 for k,v in A.items():R[k]+=v
 parts.append(up(iv.sqrt(sum(v*v for v in A.values()))))
out=dict(scope='strict source-c2.4 mean-shift of T-weighted local quartic loggate; shift operator, no physical sampling',by_order=parts,combined_L2_upper=up(iv.sqrt(sum(v*v for v in R.values()))),operator={str(k):up(v)for k,v in Op.items()},by_output=[dict(source=k,noise=m,L2_upper=up(v))for(k,m),v in R.items()])
print(out,flush=True);(P/'LOCAL_SHIFT_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
