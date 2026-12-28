"""Small exact stationary test control-variate optimization. No graph, no integration.
Float solve proposes coefficients; exact Fraction recomputation certifies any chosen residual."""
import actual_bc_combined_wick as a
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from math import factorial
import numpy as np,json
from pathlib import Path
# nonzero modes already implemented, zero includes physical constant e0
@lru_cache(None)
def f_res(k):
 if k!=a.zero:return a.f_res(k)
 out=defaultdict(F);out[(k,)]+=a.e1
 out[()]+=a.g*sum(a.K(p)/a.q(p)for p in a.W)-a.mean*(1+a.trace/2)-a.mean**3/6
 for p in a.W:
  r=a.sub(k,p)
  if r in a.WS:out[a.wr((p,r))]+=a.g*F(a.K(p)+a.K(r)-a.K(k),2)-a.mean/2
 for p in a.W:
  for r in a.W:
   s=a.sub(a.sub(k,p),r)
   if s in a.WS:out[a.wr((p,r,s))]-=F(1,6)
 return dict(out)
@lru_cache(None)
def L(word):
 out=defaultdict(F);out[word]-=sum(a.q(p)for p in word)
 for i,p in enumerate(word):
  rem=word[:i]+word[i+1:]
  for w,v in a.times_word(rem,f_res(p)).items():out[w]+=v
 return dict(out)
def avg(P):
 out=defaultdict(F)
 for pmap in a.maps:
  for w,v in P.items():
   if v:out[a.wr(pmap[p]for p in w)]+=v/48
 return {w:v for w,v in out.items()if v}
def dot(P,Q):
 if len(P)>len(Q):return dot(Q,P)
 return sum((c*Q[w]*weight(w)for w,c in P.items()if w and w in Q),F(0))
@lru_cache(None)
def weight(w):
 from collections import Counter
 z=F(1)
 for p,n in Counter(w).items():z*=factorial(n)*a.S(p)**n
 return z
b=a.b;c=a.c;d=(1,0,0);e=(0,1,0);z=a.zero
words=[
 ("power_b",a.fb),("power_c",a.fc),("power_a",a.wr((d,a.neg(d)))),
 ("zero", (z,)),("zero2",(z,z)),
 ("tri_low",a.wr((d,e,a.neg(b)))),("tri_high",a.wr((b,e,a.neg(c)))),
 ("power_bc",a.wr(a.fb+a.fc)),("power_bb",a.wr(a.fb+a.fb)),("power_cc",a.wr(a.fc+a.fc)),
 ("zero_b",a.wr((z,)+a.fb)),("zero_c",a.wr((z,)+a.fc)),
 ("resonance",a.wr((d,c,a.neg(b),a.neg(b))))
]
P=[];names=[]
for name,w in words:
 p=avg(L(w))
 # for odd/charge nonzero real source use sym conjugate. Cubic average includes inversion, so real.
 names.append(name);P.append(p);print('basis',name,len(p),flush=True)
N=len(P); means=[p.get((),F(0))for p in P]
v=[dot(p,a.Qavg)for p in P]
G=[[F(0)for i in range(N)]for j in range(N)]
for i in range(N):
 for j in range(i+1):
  G[i][j]=G[j][i]=dot(P[i],P[j])
 print('gram',i,flush=True)
gf=np.array(G,dtype=float);vf=np.array(v,dtype=float);mf=np.array(means,dtype=float)
scale=1/np.sqrt(np.diag(gf));H=gf*scale[:,None]*scale[None,:];V=vf*scale;M=mf*scale
K=np.block([[H,M[:,None]],[M[None,:],np.zeros((1,1))]])
rhs=np.r_[-V,0.];sol=np.linalg.lstsq(K,rhs,rcond=1e-12)[0][:-1]*scale
coeff=[F(round(float(v)*10**7),10**7)for v in sol]
i=max(range(N),key=lambda i:abs(means[i]));assert means[i]!=0
coeff[i]=-sum((c*m for j,(c,m) in enumerate(zip(coeff,means))if i!=j),F(0))/means[i]
assert sum((c*m for c,m in zip(coeff,means)),F(0))==0
var=a.vm_avg +2*sum((c*vi for c,vi in zip(coeff,v)),F(0))+sum((coeff[i]*coeff[j]*G[i][j]for i in range(N)for j in range(N)),F(0))
assert var>=0
fee=a.sigma*a.sqrt_upper(var);print('var',float(var),'fee',float(fee),flush=True)
out={'scope':'actual stationary identity with 13 low-degree orbit-averaged controls; coefficients proposed via float then exact Fraction certificate','basis_names':names,'coefficients':[str(x)for x in coeff],'means':[str(x)for x in means],'variance':str(var),'variance_decimal':a.fl(var),'M_abs_upper':a.fl(fee),'h_Fprime_abs_upper':a.fl(F(1,250)*2*fee),'ratio_to_cubic_only':a.fl(fee/a.fee_avg)}
(Path(__file__).parent/'SELECTED_STATIONARY_CONTROLS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
