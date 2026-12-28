"""Actual local non-bilocal P mean shift: tensor flattening bounds.
Strict downstream interval arithmetic, conditioned on upstream guarded
P/W1 coefficients. Main W0 times FIRST shift is intentionally left unpaid.
"""
import json,math
from collections import defaultdict,Counter
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
from mh_weak_B_gate_harmonic_guard import exact_build
from mh_weak_B_gate_local5_low_product import harmonic_wick,decode
from mh_weak_B_gate_hermite_line import triidx
from mh_weak_B_short_time_selection import C as Cexact
from mh_augmented_direction_covariance import W,K
iv.dps=50;h=F(1,1000);N=123;s=[1/(F(int(k))+F(9,5))for k in K];su=sum(s);vr=s+[2*h]*(2*N)
def I(x):
 v=F(x);return iv.mpf(v.numerator)/iv.mpf(v.denominator)
def up(x):
 d=10**20;k=int(float(x.b)*d)+1
 while not bool(I(F(k,d)).a>=x.b):k+=1
 return F(k,d)
def val(x):return float(up(x))
def zeros():return defaultdict(lambda:I(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a,b):return tuple(x-y for x,y in zip(a,b))
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
def norma(t):
 return math.prod(vr[i]for i in t)*math.prod(math.factorial(v)for v in Counter(t).values())
# Old reference P local5 only (not the B1 quintic part).
W0,Ph=exact_build();Pcoeff={}
for line in Path('MH_WEAK_B_GATE_LOCAL5_LOW_AUDIT.txt').read_text().splitlines():
 d,k,c,ab=line.split();t=tuple(a if a<N else a+N for a in decode(int(k),int(d)));c,ab=F(c),F(ab)
 assert ab>=abs(c);Pcoeff[t]=[c,ab]
for t,c in harmonic_wick(Ph).items():
 a=Pcoeff.setdefault(t,[F(0),F(0)]);a[0]+=c;a[1]+=abs(c)
P=defaultdict(F)
for t,(c,ab)in Pcoeff.items():
 d=sum(i<N for i in t);H=len(t)-d
 P[d,H]+=(abs(c)+F(1,10**6)*ab)**2*norma(t)*(1+F(1,10**6))
for r in read('MH_WEAK_B_GATE_LOCAL5_ALLSRC.json')['rows']:
 if r['common']+r['other']==5:P[r['common'],r['other']]+=r['guarded_display']*(1+F(1,10**6))
P={k:iv.sqrt(I(v))for k,v in P.items()}
# Exact W0 norms by source and independent proposal-noise1 grade.
V0=defaultdict(F)
for t,c in W0.items():
 assert not any(i//N==j//N and (i%N+j%N)==122 for a,i in enumerate(t)for j in t[a+1:])
 d=sum(i<N for i in t);V0[d,len(t)-d]+=c*c*norma(t)
V0={k:iv.sqrt(I(v))for k,v in V0.items()}
V1={(r['source'],r['noise']):iv.sqrt(I(r['guarded_display']*(1+F(1,10**6))))for r in read('MH_WEAK_B_GATE_WDIFF_WICK.json')['rows']}
# Exact frequency-convolution of normalized source covariance.
modes={tuple(map(int,p)):v for p,v in zip(W,s)};c=[{(0,0,0):F(1)}]
for g in range(1,4):
 a=defaultdict(F)
 for p,v in c[-1].items():
  for q,w in modes.items():a[add(p,q)]+=v*w
 c.append(a)
# Flattening e_g tensor maps contracted source + one eta index to
# residual source indices. Frequency blocks rank one: exact squared norm
# of each block is product of sums of row/column squared weights.
A={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=I(h*su/2)/sig if g==1 else I(h/6)/sig
 for r in range(g+1):
  m=max(v*sum((w for q,w in c[r].items()if neg(p,q)in modes),F(0))for p,v in c[g-r].items())
  A[g,r]=coef*iv.sqrt(I(m))
def factorial(n):return math.factorial(n)
def factor(d,g,r):
 j=d+g-2*r
 return I(factorial(r)*math.comb(d,r)*math.comb(g,r))*iv.sqrt(I(F(factorial(j),factorial(d)*factorial(g))))
def subst(p):
 out=zeros()
 for (d,H),nrm in p.items():
  if H<1:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r
    # derivative chooses H indices, tensor normalization multiplies sqrt((H-1)!/H!)
    # (no g! denominator here: A contains original unnormalized e tensor).
    f=I(H*factorial(r)*math.comb(d,r)*math.comb(g,r))*iv.sqrt(I(F(factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    out[j,H-1]+=nrm*f*A[g,r]
 return out
def mult_blocks(p,w):
 out=zeros()
 for (d,H),v in p.items():
  for (g,M),u in w.items():
   for r in range(min(d,g)+1):out[d+g-2*r,H,M]+=v*u*factor(d,g,r)
 return out
def mult(p,w):return iv.sqrt(sum((v*v for v in mult_blocks(p,w).values()),I(0)))
def degree_bounds(out):
 R=zeros()
 for k,v in out.items():R[sum(k)]+=v*v
 return {k:iv.sqrt(v)for k,v in R.items()}
def fourth(D):
 Z=zeros()
 for d,v in D.items():
  for e,w in D.items():
   for r in range(min(d,e)+1):Z[d+e-2*r]+=factor(d,e,r)*iv.sqrt(v*w)
 return iv.sqrt(iv.sqrt(sum((v*v for v in Z.values()),I(0))))
Q=P;D=zeros();rows=[];tail=zeros();first_eta2=zeros()
for order in (1,2,3):
 Q={k:v/I(order)for k,v in subst(Q).items()}
 for k,v in Q.items():D[k]+=v
 for k,v in mult_blocks(Q,V1).items():tail[k]+=v
 if order>1:
  for k,v in mult_blocks(Q,V0).items():tail[k]+=v
 elif order==1:
  first_eta2=mult_blocks({k:v for k,v in Q.items()if k[1]==2},V0)
 rows.append(dict(order=order,W0_bound=val(mult(Q,V0)),W1_bound=val(mult(Q,V1)),W0_upper_fraction=str(up(mult(Q,V0))),W1_upper_fraction=str(up(mult(Q,V1)))))
# Wq times total ΔP; improve L4 using product formula + Nelson 4->p.
D2=zeros()
for (d,H),v in D.items():D2[d+H]+=v*v
def Pshift_lp(p):return fourth({d:I((p-1)/3)**d*v for d,v in D2.items()})
c3=fourth({3:I(1)})
modes_index=[tuple(map(int,p))for p in W]
def xn(k,p):
 assert modes_index[k]!=(0,0,0)and p%2==0
 return iv.sqrt(I(s[k]))*I(factorial(p//2))**I(F(1,p))
def en(k,p,g):
 if g==1:return I(h*su/2)*xn(k,p)
 return c3*I(F(p-1,3))**I(F(3,2))*iv.sqrt(I(h*h*c[3][modes_index[k]]/6))
dr=[1-h*(F(k)+F(17,10))for k in (9,18,45)]
Cs=[Cexact[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)]
parts={}
for (a,b),(px,pe,pf)in {(1,1):(10,12,14),(1,3):(24,24,6),(3,1):(24,6,24),(3,3):(32,8,8)}.items():
 pp=1/(F(1,2)-F(1,px)-F(1,pe)-F(1,pf));assert pp>=4
 z=I(0)
 for l in range(3):
  p=(l+1)%3;q=(l+2)%3
  for t in triidx:z+=I(abs(Cs[l])/len(triidx))*xn(int(t[l]),px)*en(int(t[p]),pe,a)*en(int(t[q]),pf,b)
 z*=Pshift_lp(pp);parts[f'{a}{b}']=str(up(z))
paid=sum(F(r['W0_upper_fraction'])for r in rows[1:])+sum(F(r['W1_upper_fraction'])for r in rows)+sum(F(v)for v in parts.values())
tail_degrees=degree_bounds(tail);eta2_degrees=degree_bounds(first_eta2)
res=dict(tail_degree_bounds_W0_orders2_3_W1_all={str(k):str(up(v))for k,v in tail_degrees.items()},tail_degree_L2=val(iv.sqrt(sum((v*v for v in tail_degrees.values()),I(0)))),first_eta2_degree_bounds={str(k):str(up(v))for k,v in eta2_degrees.items()},first_eta2_L2=val(iv.sqrt(sum((v*v for v in eta2_degrees.values()),I(0)))),scope='exact actual local P mean shift except quintic; only W0×FIRST shift still unpaid (loose separate bound retained). W1 bounds conditional on guarded Wdiff Wick coefficients',operator_upper={str(k):val(v)for k,v in A.items()},rows=rows,Wquadratic_parts=parts,paid_except_W0_first_L2_bound=float(paid),paid_except_W0_first_fraction=str(paid))
Path('MH_WEAK_B_GATE_PSHIFT_TAIL_DIRECTED.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
