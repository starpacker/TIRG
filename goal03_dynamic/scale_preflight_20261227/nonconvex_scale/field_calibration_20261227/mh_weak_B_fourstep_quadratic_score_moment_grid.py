"""Strict actual accepted score L4 and deterministic-only quadratic wedge subterm.
No gate/dual residual/full Q certification."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
from collections import defaultdict,Counter
from itertools import product
from math import factorial,comb,nextafter,inf
from mh_weak_B_prep_signed_stein_exact_export import exact_H
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product
from math import factorial,comb,nextafter,inf
from pathlib import Path
from mpmath import iv
import json
from mh_augmented_direction_covariance import W,K,ix
iv.dps=50;N=123;h=F(1,1000);a0=F(7,10);s=[1/(F(int(k))+F(9,5))for k in K];vr=s+[2*h]*N
Q=[F(int(k)+1)for k in K];d0=[1-h*q for q in Q];D=[1-h*(q+a0)for q in Q]
modes=[tuple(map(int,w))for w in W];idx={k:i for i,k in enumerate(modes)}
def I(x):
 x=F(x);return iv.mpf(x.numerator)/iv.mpf(x.denominator)
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
def zeros():return defaultdict(lambda:I(0))
def add(t,q):return tuple(p+r for p,r in zip(t,q))
def sub(t,q):return tuple(p-r for p,r in zip(t,q))
def rev(i):return i//N*N+122-i%N
def addraw(A,t,c):A[tuple(sorted(t))]+=c
# r_i=.7 x_i-Π(x^3)_i/6
def rpoly(k):
 R=defaultdict(F);R[(k,)]=a0
 for p in range(N):
  for q in range(N):
   j=idx.get(sub(sub(modes[k],modes[p]),modes[q]))
   if j is not None:addraw(R,(p,q,j),-F(1,6))
 return R
def rp(p,q):
 A=defaultdict(F)
 for t,c in rpoly(q).items():addraw(A,(p,)+t,c*D[p])
 for t,c in rpoly(p).items():addraw(A,(q,)+t,c*D[q])
 return A
def substitute(A):
 B=defaultdict(F)
 for t,c in A.items():
  for flags in product((False,True),repeat=len(t)):
   v=c;key=[]
   for i,f in zip(t,flags):
    v*=1 if f else d0[i];key.append(i+N if f else i)
   addraw(B,key,v)
 return {t:c for t,c in B.items()if c}
def wick(A):
 B=defaultdict(F)
 def rec(t,left,c):
  if not t:addraw(B,left,c);return
  x=t[0];rec(t[1:],left+(x,),c)
  for j,y in enumerate(t[1:]):
   if rev(x)==y:rec(t[1:j+1]+t[j+2:],left,c*vr[x])
 for t,c in A.items():
  if c:rec(t,(),c)
 return {t:c for t,c in B.items()if c}
def norms(A):
 B=defaultdict(F)
 for t,c in wick(A).items():
  nrm=c*c
  for i in t:nrm*=vr[i]
  for j in Counter(t).values():nrm*=factorial(j)
  d=sum(i<N for i in t);B[d,len(t)-d]+=nrm
 return B
# exact flattening tensor substituting actual mean e=-hΠx³/6 for one noise.
R={(0,0,0):F(1)};cs=[R];cov={p:v for p,v in zip(modes,s)}
for k in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in cov.items():C[add(p,q)]+=v*w
 cs.append(C)
Op={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=(I(h*sum(s)/2)if g==1 else I(h/6))/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if sub(p,q)in idx),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def shift(P):
 Z=zeros()
 for (d,H),nrm in P.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    fac=I(H*factorial(r)*comb(d,r)*comb(g,r))*iv.sqrt(I(F(factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    Z[j,H-1]+=nrm*Op[g,r]*fac
 return Z
def fourth(deg):
 Z=zeros()
 for d,v in deg.items():
  for e,w in deg.items():
   for r in range(min(d,e)+1):
    j=d+e-2*r;c=I(factorial(r)*comb(d,r)*comb(e,r))*iv.sqrt(I(F(factorial(j),factorial(d)*factorial(e))))
    Z[j]+=c*iv.sqrt(v*w)
 return iv.sqrt(iv.sqrt(sum((v*v for v in Z.values()),I(0))))
cap=iv.exp(I(F(24,25)))/I('0.9037998246297136')

from mh_weak_B_four_step_charged import HERE,np
tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz')
Hol=exact_H(tr);so=[1/(F(int(k))+F(17,10)) for k in K]
# physical raw polynomial from exact normalized old Wick coefficients
P=zeros()
for t,c in Hol.items():
 co=I(c)/iv.sqrt(I(__import__('math').prod(so[i]for i in t)));P[t]+=co
 if len(t)==3:
  for j,i in enumerate(t):
   p,q=t[(j+1)%3],t[(j+2)%3]
   if rev(p)==q:P[i,]+= -co*I(so[p])
def subst_iv(A):
 B=zeros()
 for t,c in A.items():
  for flags in product((False,True),repeat=len(t)):
   v=c;key=[]
   for i,f in zip(t,flags):v*=I(1 if f else d0[i]);key.append(i+N if f else i)
   B[tuple(sorted(key))]+=v
 return B
def wick_iv(A):
 B=zeros()
 def rec(t,left,c):
  if not t:B[tuple(sorted(left))]+=c;return
  x=t[0];rec(t[1:],left+(x,),c)
  for j,y in enumerate(t[1:]):
   if rev(x)==y:rec(t[1:j+1]+t[j+2:],left,c*I(vr[x]))
 for t,c in A.items():rec(t,(),c)
 return B
Y=subst_iv(P);dif=zeros();dif.update(Y)
for t,c in P.items():dif[t]-=c
def stratum(A):
 R=zeros()
 for t,c in wick_iv(A).items():
  nrm=I(__import__('math').prod(vr[i]for i in t)*__import__('math').prod(factorial(j)for j in Counter(t).values()))
  d=sum(i<N for i in t);R[d,len(t)-d]+=(c**2)*nrm
 return {k:iv.sqrt(iv.mpf([max(0,z.a),z.b]))for k,z in R.items()}
def merge(A,B):
 R=zeros();R.update(A)
 for k,v in B.items():R[k]+=v
 return R
def prod(A,B):
 Z=zeros()
 for (d,H),v in A.items():
  for (e,M),w in B.items():
   for r in range(min(d,e)+1):
    for q in range(min(H,M)+1):
     j=d+e-2*r;k=H+M-2*q
     c=I(factorial(r)*comb(d,r)*comb(e,r)*factorial(q)*comb(H,q)*comb(M,q))*iv.sqrt(I(F(factorial(j)*factorial(k),factorial(d)*factorial(e)*factorial(H)*factorial(M))))
     Z[j,k]+=c*v*w
 return Z
def L2(A):return iv.sqrt(sum((v*v for v in A.values()),I(0)))
def L4(A):return iv.sqrt(L2(prod(A,A)))
Z=stratum(dif);Y1=stratum(Y)
for j in (1,2,3):Y1={k:v/I(j)for k,v in shift(Y1).items()};Z=merge(Z,Y1)
H4=iv.sqrt(iv.sqrt(cap))*L4(Z)
sigma_g2=sum(F(int(k))*x for k,x in zip(K,s))/3
f4=I(F(1,50)*sigma_g2)*iv.sqrt(iv.sqrt(I(945)*cap))
T4=iv.sqrt(I(2*h))*iv.sqrt(iv.sqrt(I(3)))*f4
w=json.loads(Path('MH_WEAK_B_FOURSTEP_DETERMINISTIC_DIRICHLET.json').read_text(),parse_float=F)
cs=list(map(F,('-.32214523903207487','.055769820959041455','-.9450461216465383')))
cam=[ix[(1,0,0)],ix[(1,1,0)],ix[(-2,-1,0)]]
tot=I(0)
for l,r in enumerate(w['rows']):
 a,b=r['a'],r['b'];da=D[cam[(l+1)%3]]*D[cam[(l+2)%3]];db=D[cam[l]]
 tot+=I(abs(cs[l])*(2+da+db))*iv.sqrt(I(2))/2*(I(a['actual_mu_det_L4']*b['actual_sqrt_Dirichlet_det']+b['actual_mu_det_L4']*a['actual_sqrt_Dirichlet_det']))
res=dict(scope='accepted J and J+[H,K] score L4 via exact field chi-square fourth moment, physical H cubic proposal difference, and deterministic residual h*r-only wedge; all actual gate remainder terms unproved',f_L4=up(f4),T_L4=up(T4),H_delta_L4=up(H4),combined_T_L4=up(T4+H4),J_det_Q_abs=up(tot*T4),combined_det_Q_abs=up(tot*(T4+H4)))
Path('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_BOUND.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
# All even score moments from local chi-square and conditional normal.
M=[]
for p in (2,4,6,8,10,12,16,20,32):
  # ||f||_p <= .02*sigma_g²*(chi²_3 p-th raw moment * cap)^(1/p)
  fn=I(F(1,50)*sigma_g2)*(I(__import__('math').prod(3+2*j for j in range(p)))*cap)**I(F(1,p))
  tn=iv.sqrt(I(2*h))*(I(__import__('math').prod(2*j-1 for j in range(1,p//2+1)))**I(F(1,p)))*fn
  if p==2:tn=iv.mpf([0,min(tn.b,iv.sqrt(I(F(455,10000))).b)])
  hn=(cap**I(F(1,p)))*sum((I(p-1)**I(F(d+H,2))*v for (d,H),v in Z.items()),I(0))
  if p==4:hn=H4
  if p==2:hn=iv.sqrt(cap)*L2(Z)
  M.append(dict(p=p,T=up(tn),TH=up(tn+hn),dH=up(hn)))
Path('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_MOMENT_GRID.json').write_text(json.dumps(M,indent=2)+'\n');print(M)
