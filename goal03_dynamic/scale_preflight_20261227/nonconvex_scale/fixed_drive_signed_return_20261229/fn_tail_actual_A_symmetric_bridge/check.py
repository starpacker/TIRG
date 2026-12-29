from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter,defaultdict
from math import factorial,isqrt
import json,contextlib,io
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'; e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],e)
W=e['W'];WS=set(W);neg=e['neg'];sub=e['sub'];s=e['s'];D=F(9665,1000);h=F(1,250)
def sqrtup(x,L=10**10):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
def fourth(x):return sqrtup(sqrtup(x))
def wick(r):
 z=defaultdict(F);z[r]+=1
 for i,j in combinations(range(len(r)),2):
  if r[i]==neg(r[j]):
   rr=r[:i]+r[i+1:j]+r[j+1:]
   for p,v in wick(rr).items():z[p]+=s(r[i])*v/(1+int(len(r)==4 and len(p)==0))
 return z
# For degrees <=4 this recursion counts double contractions exactly once; triple not needed.
def gn(poly):
 z=defaultdict(F)
 for r,v in poly.items():
  for k,w in wick(r).items():z[k]+=v*w
 out=defaultdict(F)
 for r,v in z.items():
  n=F(1)
  for k,i in Counter(r).items():n*=factorial(i)*s(k)**i
  out[len(r)]+=v*v*n
 return out
def d(poly,k):
 out=defaultdict(F)
 for r,v in poly.items():
  if k in r:
   rr=list(r);rr.remove(k);out[tuple(rr)]+=v*r.count(k)
 return out
def prod(p,q):
 out=defaultdict(F)
 for r,v in p.items():
  for t,w in q.items():out[tuple(sorted(r+t))]+=v*w
 return out
def add(out,p,c=F(1)):
 for r,v in p.items():out[r]+=c*v
 return out
def chaossum(ds,p):
 return sum(sqrtup(v)*sqrtup(F((p-1)**n)) for n,v in ds.items())
def gradnorm(p):
 out=defaultdict(F)
 for k in W:add(out,gn(d(p,k)))
 return out
K=lambda k:9*sum(x*x for x in k)
def V(k,kind):
 z=defaultdict(F)
 for p in W:
  l=sub(k,p)
  if l not in WS:continue
  j=-(K(p)+K(l));t=9*sum(x*y for x,y in zip(p,l));v={'J':j,'lambda':t-j,'sum':t}[kind]
  z[tuple(sorted((p,l)))]+=v
 return z
def R(k):
 z=defaultdict(F);z[(k,)]=F(-3,2)
 for i in W:
  for j in W:
   l=sub(sub(k,i),j)
   if l in WS:z[tuple(sorted((i,j,l)))]+=F(1,6)
 return z
q=(2,2,0);a=(1,0,0);b=(1,1,0);c=(1,2,0)
# norms for fixed anchor f and residual polynomial R_f=(A-lambda)f, same q parity sector
anchors={'q':{(q,):F(1)},'F':{tuple(sorted((a,c))):F(1)},'G':{(b,b):F(1)}}
RR={'q':R(q),'F':add(prod(R(a),{(c,):F(1)}),prod(R(c),{(a,):F(1)})),'G':prod(R(b),{(b,):F(2)})}
# Charge-specific residual and its gradient use direct Gaussian comparator and hypercontractivity
nr={}
for name,p in RR.items():
 n=gn(p);g=gradnorm(p)
 nr[name]=[sqrtup(D*sum(n.values())),sqrtup(D*sum(g.values())),fourth(D)*chaossum(n,4),fourth(D)*chaossum(g,4)]
 print(name,[float(x)for x in nr[name]],flush=True)
# Weighted force vector norms, no independence: exact Gaussian Wick of same polynomial product.
out={}
for kind in ('J','lambda','sum'):
 Vp={k:V(k,kind)for k in W};vnorm=defaultdict(F)
 for vv in Vp.values():add(vnorm,gn(vv))
 V2=sqrtup(D*sum(vnorm.values()));V4=fourth(D)*chaossum(vnorm,4)
 caps={}
 for name,p in anchors.items():
  vf=F(0);dot=defaultdict(F)
  for k in W:
   vf+=sum(gn(prod(p,Vp[k])).values());add(dot,prod(d(p,k),Vp[k]))
  caps[name]=[sqrtup(D*vf),sqrtup(D*sum(gn(dot).values()))]
  print(kind,name,[float(x)for x in caps[name]],flush=True)
 # First-order semigroup errors, dropping damping (valid), normalized by h.
 # |D(u,v)| <= .5(||Vu||2||∇v||2+||V∇u||2||v||2); mixed via L4×L4×L2.
 result={}
 for name in ('F','G'):
  nq,ng=nr['q'],nr[name];Uq,Ug=caps['q'],caps[name]
  feeq=h/4*(Ug[0]*nq[1]+Ug[1]*nq[0]);feeg=h/4*(Uq[0]*ng[1]+Uq[1]*ng[0]);mix=h*h/12*V2*(nq[2]*ng[3]+nq[3]*ng[2]);tot=feeq+feeg+mix
  result[name]=[str(x) for x in (feeq,feeg,mix,tot)]
  print('fees',kind,name,[float(x)for x in (feeq,feeg,mix,tot)],flush=True)
 out[kind]={'V2':str(V2),'caps':{n:[str(x)for x in v]for n,v in caps.items()},'fees':result}
print(json.dumps(out,indent=2))
