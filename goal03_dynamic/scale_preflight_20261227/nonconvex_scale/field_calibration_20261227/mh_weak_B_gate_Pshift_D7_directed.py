"""D7 deterministic local first order mean-shift term: exact raw η1
source-four coefficient norms from audited masked P5 expansion; replace
one eta index by e1/e3, split visible and hidden source Hilbert factors.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import json,math
from mpmath import iv
from mh_weak_B_gate_harmonic_guard import exact_build
from mh_weak_B_gate_hermite_line import triidx
from mh_augmented_direction_covariance import W,K
iv.dps=50;h=F(1,1000);N=123;s=[1/(F(int(k))+F(9,5))for k in K];S=sum(s)
vis=set(map(int,triidx.ravel()));mode=[tuple(map(int,v))for v in W];ms=set(mode)
def I(x):
 a=F(x);return iv.mpf(a.numerator)/iv.mpf(a.denominator)
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
def zeros():return defaultdict(lambda:I(0))
def up(x):
 d=10**20;k=int(float(x.b)*d)+1
 while not bool(I(F(k,d)).a>=x.b):k+=1
 return F(k,d)
def add(p,q):return tuple(p[i]+q[i]for i in range(3))
def sub(p,q):return tuple(p[i]-q[i]for i in range(3))
cv={(0,0):{(0,0,0):F(1)},(1,0):{mode[i]:s[i]for i in vis},(0,1):{mode[i]:s[i]for i in range(N)if i not in vis}}
for n in (2,3):
 for a in range(n+1):
  b=n-a;p,q=(cv[a-1,b],cv[1,0])if a else (cv[a,b-1],cv[0,1]);v=defaultdict(F)
  for i,z in p.items():
   for j,w in q.items():v[add(i,j)]+=z*w
  cv[a,b]=v
sig=iv.sqrt(I(2*h));A={}
for g in (1,3):
 for gv in range(g+1):
  gh=g-gv;co=(I(h*S/2)if g==1 else I(h/6))*I(math.comb(g,gv))/sig
  for rv in range(gv+1):
   for rh in range(gh+1):
    # rank-one Fourier blocks on the typed visible/hidden flattening.
    m=max(v*sum((w for q,w in cv[rv,rh].items()if sub(p,q)in ms),F(0))for p,v in cv[gv-rv,gh-rh].items())
    A[gv,gh,rv,rh]=co*iv.sqrt(I(m))
P={(r['common'],r['hidden']):iv.sqrt(I(r['guarded_display']*(1+F(1,10**6))))for r in read('MH_WEAK_B_GATE_PSHIFT_D7_SPLIT.json')['rows']}
def fac_un(d,g,r):return I(math.factorial(r)*math.comb(d,r)*math.comb(g,r))*iv.sqrt(I(F(math.factorial(d+g-2*r),math.factorial(d))))
def fac(d,e,r):return fac_un(d,e,r)/iv.sqrt(I(math.factorial(e)))
T=zeros()
for (d,e),v in P.items():
 for (gv,gh,rv,rh),a in A.items():
  if rv>d or rh>e:continue
  p,q=d+gv-2*rv,e+gh-2*rh
  T[p,q]+=v*a*fac_un(d,gv,rv)*fac_un(e,gh,rh)
# W0 all source support is visible (verified), separate independent η1 grade.
W0,_=exact_build();WW=defaultdict(F)
for t,v in W0.items():
 assert all(i in vis for i in t if i<N)
 assert not any(i//N==j//N and i%N+j%N==122 for a,i in enumerate(t)for j in t[a+1:])
 from collections import Counter
 z=v*v*math.prod((s[i]if i<N else 2*h)for i in t)*math.prod(math.factorial(k)for k in Counter(t).values())
 d=sum(i<N for i in t);WW[d,3-d]+=z
Z=zeros()
for (d,e),v in T.items():
 for (g,M),w in WW.items():
  for r in range(min(d,g)+1):Z[d+g-2*r,e,M]+=v*iv.sqrt(I(w))*fac(d,g,r)
D=zeros()
for k,v in Z.items():D[sum(k)]+=v*v
res=dict(scope='Wlin times deterministic raw source degree7 local mean first order shift ONLY; no harmonic/eta contractions, upstream exact masked raw coefficient guard',degree_upper={str(k):str(up(iv.sqrt(v)))for k,v in D.items()},L2_upper=float(up(iv.sqrt(sum(D.values(),I(0))))))
Path('MH_WEAK_B_GATE_PSHIFT_D7_DIRECTED.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
