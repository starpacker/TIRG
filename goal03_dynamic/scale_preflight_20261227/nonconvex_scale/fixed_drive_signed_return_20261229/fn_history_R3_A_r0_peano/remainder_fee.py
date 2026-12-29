"""Actual two-sided Duhamel second residual norm using gamma comparator.
A conservative global L4 bound; no physical integrations or actual sign claim."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt,comb
import json
root=Path(__file__).resolve().parent
src=root/'first_source.py';e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
W=e['W'];Dword=e['Dword'];norm=e['norm'];Dk=e['Dk'];Fa=e['Fa'];G=e['G'];a=e['a'];expiv=e['expiv'];h=e['h'];r=e['r']
def sqrtup(x,D=10**10):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def ranknorm(poly):
 z=defaultdict(F)
 for w,v in poly.items():z[len(w)]+=v*v*norm(w)
 return z
def dif(poly,k):
 z=defaultdict(F)
 for w,v in poly.items():
  if k in w:
   t=list(w);t.remove(k);z[tuple(t)]+=v*w.count(k)
 return z
def Lp(n,p):return sum(sqrtup(F((p-1)**k))*sqrtup(v)for k,v in n.items())
Dv=defaultdict(F);DDv=defaultdict(F)
for k in W:
 p=dict(Dk(k))
 for n,v in ranknorm(p).items():Dv[n]+=v
 for j in W:
  for n,v in ranknorm(dif(p,j)).items():DDv[n]+=v
D8=Lp(Dv,8);DD8=Lp(DDv,8);amax=max(map(a,W));caps={}
a0=4*(r+F(25,12))
# M= a0 Δ^3−(a0−1) Δ^4. True mixed OU/actual time simplex Z2; triangle as fallback.
mc=[(-1)**j*(a0*(comb(3,j)if j<=3 else 0)-(a0-1)*comb(4,j))for j in range(5)]
Mabs=sum(abs(v)*expiv(r*j)[1]for j,v in enumerate(mc))
rho4=sqrtup(sqrtup(F('9.665')))
for name,f in [('F',Fa),('G',G)]:
 ns=ranknorm(Dword(f));C1=C2=F(0)
 for n,v in ns.items():
  if n>=1:C1+=sqrtup(n*amax*F(7**(n-1))*v)
  if n>=2:C2+=amax*sqrtup(n*(n-1)*F(7**(n-2))*v)
 # for any u,v≥0, exponentials contract gamma each rank; true final semigroup
 # gradient L4 contraction. ||∇ D P_v^gamma D P_u^gamma f||4_mu bound:
 C=rho4*(DD8*C1+D8*C2)
 B2=Mabs*C
 caps[name]={'D_f_gamma_rank_norms_sq':{k:float(v)for k,v in ns.items()},'actual_grad_second_insertion_upper':float(C),'actual_grad_B_second_remainder_upper':float(B2),'exact_C':str(C)}
out={'scope':'rigorous true actual A vs Gaussian two-sided Duhamel higher insertion conservative norm, not actual residual estimate','D_gamma_vector_L8_upper':float(D8),'gradD_gamma_Hilbert_L8_upper':float(DD8),'filtered_Mh_coefficient_l1':float(Mabs),'endpoint_caps':caps,'target_actual_N_centered_residual':8.855e-5}
print(json.dumps(out,indent=2))
