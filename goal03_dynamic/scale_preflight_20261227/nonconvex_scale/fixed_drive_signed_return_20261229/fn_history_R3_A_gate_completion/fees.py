"""Original fixed g/h marginal fee preflight, no physical simulations."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,factorial
from itertools import combinations
import json,hashlib
root=Path(__file__).resolve().parent.parent
h=F(1,250);sigma=F('.4251917227372341')
q=[F('11.974'),F('47.974'),F('20.974'),F('20.974')]
sn=json.loads((root/'recovery_archives/collab/TIRG_Phase03_mixing/base/sensor.json').read_text(),parse_float=F)['noise']
nu=[sn[str(k)]for k in [9,45,18,18]];V=[1/r+s for r,s in zip(q,nu)]
def sqrtup(x,d=10**14):return F(isqrt(x.numerator*d*d//x.denominator)+1,d)
def fourthup(x):return sqrtup(sqrtup(x))
def expneg_up(r,N=140):
 z=t=F(1)
 for i in range(1,N+1):t*=r/i;z+=t
 return 1/z
def actual_moment(mean,second):
 return mean+sigma*sqrtup(second-mean**2)
def circ_p(s,p):
 m=p//2
 return actual_moment(factorial(m)*s**m,factorial(2*m)*s**(2*m))
P2=actual_moment(2*V[0]*V[1]*V[2]**2,96*V[0]**2*V[1]**2*V[2]**4)
# True marginal rotational symmetry group of c shell: 12 unoriented modes; exact reference independent.
def probtail(t):
 p=expneg_up(F(t))
 # p exact only upper; variance<=p, enough (no nonmonotone substitution).
 return p+sigma*sqrtup(p/12)
# two endpoints union probability bound: gate c factor support crossing threshold.
# Bc discrete gate change <=1_E (other factors bounded; path gate-values AVF).
boundary={}
for t in [4,9]:
 p=probtail(t);cap=2*sqrtup(P2*2*p)
 boundary[str(t)]={'one_frame_tail_upper':float(p),'pair_boundary_Eabs_upper':float(cap),'exact':str(cap)}
# actual drift D4 old archive (D=b+q X); OU innovation decomposition from fn_field B proof.
mom=json.loads((root/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.json').read_text())['1']
D4=[sqrtup(F(mom[k]['norm4_squared']))for k in ['a','c','d','d']]
M4=[fourthup(circ_p(v,4))for v in V]
# latent X4 factor and exact Brownian/exposure circular moments; bound by Minkowski
Delta4=[r*h*fourthup(circ_p(1/r,4))+fourthup(2*(2*h)**2)+h*d+fourthup(8*s*s) for r,d,s in zip(q,D4,nu)]
# c anchored index1. C_i³ triple includes c, other leg M; R_i pair includes c.
c=1
Ccap=F(0);Rcap=F(0)
for I in combinations(range(4),3):
 if c not in I:continue
 l=next(i for i in range(4)if i not in I);term=M4[l]
 for i in I:term*=Delta4[i]
 Ccap+=term
for j in range(4):
 if j==c:continue
 term=Delta4[c]*Delta4[j]
 for k in range(4):
  if k not in (c,j):term*=M4[k]
 Rcap+=term
Qcap=F(1)
for d in Delta4:Qcap*=d
Wc_lower=h*F('9.1726983420694e-6')
out={'scope':'original actual fixed g,h; absolute correction upper, not lower on true signed fee','noise_variances':list(map(float,nu)),'observed_midpoint_L4_caps':list(map(float,M4)),'observed_increment_L4_caps':list(map(float,Delta4)),'P2_upper':float(P2),'boundary_pair_guard':boundary,'C_c_abs_cap':float(Ccap),'R_c_abs_cap':float(Rcap),'Q4_abs_cap':float(Qcap),'AVF_contact_abs_cap':float(Ccap/3+Rcap/2+Qcap/8),'c_anchored_contact_abs_cap':float(Rcap/2+Qcap/8),'archive_full_Wc_lower':float(Wc_lower),'source_sha256':{str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [root/'recovery_archives/collab/TIRG_Phase03_mixing/base/sensor.json',root/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.json',root/'recovery_archives/collab/TIRG_Phase03_mixing/local/fields.md']}}
print(json.dumps(out,indent=2))
# Exact monotone effective gate difference for hard detector threshold p<=9.
# Gamma CDF difference = Poisson(t) pmf at N+m+1. Poisson pmf max<=1/sqrt(floor t)
# by elementary Stirling lower; floor t>=1. For C4 monotone gate mixture, use lower threshold4.
def sqrtlo(x,d=10**14):return F(isqrt(x.numerator*d*d//x.denominator),d)
def gamma_contact_bounds(threshold):
 ix=[0,2,1] # (a,b,c) unique indices
 width=[]
 for i in ix:
  t=F(threshold)*V[i]/nu[i];n=t.numerator//t.denominator
  width.append(1/sqrtlo(F(n)))
 # g_i exponents per (a,b,c); f missing corresponding index.
 fields=[1/q[i]for i in ix]
 def abs_pair(exps,miss):
  e1=e2=F(1)
  for s0,m in zip(fields,exps):
   e1*=factorial(m)*s0**m;e2*=factorial(2*m)*s0**(2*m)
  return sqrtup(actual_moment(e1,e2)*circ_p(fields[miss],2))
 return {'shape_difference_uniform_caps':list(map(float,width)),
  'actual_a_effective_gate_contact_abs_bound':float(2*(width[0]+width[2])*abs_pair([0,2,1],0)),
  'actual_b_effective_gate_contact_abs_bound':float(2*(width[1]+width[2])*abs_pair([1,1,1],1))}
print(json.dumps({'scope':'detector effective per-leg gate differences, actual density moment fee (not signed contact or physical dynamics)','hard_D3':gamma_contact_bounds(9),'smooth_D2_D3':gamma_contact_bounds(4)},indent=2))
# Under per-leg latent transfer, original c gate preserved exactly, so latent AVF
# contacts may be priced without exposure noise; this is a bound for a different
# latent representation, not a new instrument.
Mx=[fourthup(circ_p(1/r,4))for r in q]
Dx=[r*h*fourthup(circ_p(1/r,4))+fourthup(2*(2*h)**2)+h*d for r,d in zip(q,D4)]
Rlat=F(0)
for j in range(4):
 if j==c:continue
 z=Dx[c]*Dx[j]
 for k in range(4):
  if k not in (c,j):z*=Mx[k]
 Rlat+=z
Qlat=F(1)
for u in Dx:Qlat*=u
print(json.dumps({'scope':'latent c-effective gate completion contact, physical h, exact detector mean first taken','latent_Delta4_caps':list(map(float,Dx)),'c_anchored_contact_abs_upper':float(Rlat/2+Qlat/8),'exact':str(Rlat/2+Qlat/8)},indent=2))
