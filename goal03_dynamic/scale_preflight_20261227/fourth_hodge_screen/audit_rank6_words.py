"""Independent exact rational position-subset products on selected rank6 words.
This checks implementation signs/coefficients; full orbit count checked separately.
"""
import sys,json,ctypes as ct
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import prod,factorial as fac
import numpy as np
import runpy,types
rr=types.SimpleNamespace(**runpy.run_path(str(Path(__file__).resolve().parent/"rank6_exact.py")))
auditdir=Path(__file__).resolve().parent/"audit_native";auditdir.mkdir(exist_ok=True)
rr.compile.__globals__["here"]=auditdir
sys.path.insert(0,'/tmp/tirg-scale-preflight-20261227/visible_stein_third')
import conditional_lift as cl
fh=cl.fh;q=cl.q;idx=fh.index
S={tuple(tuple(x)for x in row['W']):{tuple(z):F(a)for z,a,e in row['A']}for row in json.load(open('/tmp/tirg-certificate-20261226/third_hodge_rank4.json'))['table']}
@cache
def third(W,z):
 b=bytes(idx[x]for x in W);w=min(fh.images(b))
 A=S[tuple(fh.vectors[x]for x in w)]
 vals={A[fh.vectors[g[idx[z]]]]for g in fh.group if bytes(sorted(b.translate(g)))==w}
 assert len(vals)==1
 return vals.pop()
@cache
def K(i,k,H):
 if i==fh.neg(k) or i not in q or k not in q:return F()
 W=tuple(sorted(H+(i,fh.neg(k))));d=len(W)-1
 if cl.total(W)!=(0,0,0):return F()
 p,A,L=fh.slots(W)
 z=fh.neg(k)
 return d*(A[z]-A[i]+third(W,z)-third(W,i))/L
@cache
def coeff(k,H):
 if k not in q:return F()
 s=F()
 for u,v in [(3,3),(4,2)]:
  for J in combinations(range(6),u):
   L=tuple(H[j]for j in J);R=tuple(H[j]for j in range(6)if j not in J);i=cl.total(L)
   if i not in q:continue
   G=cl.g(i,L)*cl.multi(L)/fac(u)
   s+=fac(u)*fac(v)*G*K(i,k,R)
 return s
a=rr.compile();rng=np.random.default_rng(202612270253);n=0;worst=F();count=0
a.inspect.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p]
while n<100:
 L=tuple(fh.vectors[int(i)]for i in rng.integers(123,size=6));z=fh.neg(cl.total(L))
 if z not in q:continue
 W=tuple(sorted(L+(z,)));n+=1
 cval={};E={}
 for z in set(W):
  H=list(W);H.remove(z);H=tuple(H)
  R=coeff(fh.neg(z),H)
  c=(ct.c_int64*2)();assert a.inspect(idx[fh.neg(z)],bytes(idx[x]for x in H),6,c)==0
  err=abs(R*2**52-c[0]);
  if err>c[1]:print("MISMATCH",W,z,float(R*2**52),c[:],float(err),flush=True);raise AssertionError("coefficient")
  if c[1]:worst=max(worst,err/c[1])
  count+=1;cval[z]=R
 p=sum(q[z]*cval[z]for z in W)/sum(q[z]for z in W)
 assert all(p+sum(q[u]*(cval[z]-cval[u])/sum(q[i]for i in W)for u in W)==cval[z]for z in set(W))
 if n%20==0:print(n,count,float(worst),flush=True)
a.release();ret=dict(scope='independent exact rational rank-six coefficient word audit (100 words, not all coefficients)',words=n,coefficients=count,max_error_over_allowance=float(worst),status='PASS')
(rr.here/'audit_rank6_words.json').write_text(json.dumps(ret,indent=2));print(ret,flush=True)
