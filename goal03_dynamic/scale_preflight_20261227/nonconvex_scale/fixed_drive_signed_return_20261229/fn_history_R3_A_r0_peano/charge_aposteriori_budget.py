"""Actual charged L4 a posteriori sufficient residual targets for chosen first-order curves."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from collections import defaultdict
import json,hashlib
root=Path(__file__).resolve().parent;src=root/'first_source.py';e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
Fa,G=e['Fa'],e['G'];Dword=e['Dword'];lam=e['lam'];BB=e['BB'];divdiff=e['divdiff'];mid=e['midpoint'];norm=e['norm'];a=e['a']
def sqrtup(x,D=10**12):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
rho4=sqrtup(sqrtup(F('9.665')))
# Gradient Hilbert exact gamma norm: sum over k derivative monomial n times.
# Distinct input words may derivative to same output only if original same, so diagonal.
def grad_ranks(poly):
 z=defaultdict(F)
 for w,v in poly.items():
  if not w:continue
  z[len(w)-1]+=v*v*norm(w)*sum(a(k) for k in w) # n factors sum covariance precision
 return z
def gl4(n):
 # general true L4 comparator, refined chaos kurtosis where known
 k4={0:1,1:3,2:15,3:93,4:639}
 return rho4*sum(sqrtup(sqrtup(F(k4[k]))) *sqrtup(v) if k in k4 else sqrtup(F(3**k))*sqrtup(v) for k,v in n.items())
kappa=F(91,4);Dtot={}
for name,f in [('F',Fa),('G',G)]:
 D=Dword(f);L0=lam(f);Lmin=min([L0]+[lam(w)for w in D])
 assert Lmin>kappa
 # t e^{-(Lmin−κ)t} ≤1/(e (Lmin−κ))<.368/(Lmin−κ)
 tf=F('.368')/(Lmin-kappa)
 bf= F(1) if name=='G' else gl4(grad_ranks({f:F(1)}))
 d4=gl4(grad_ranks(D))
 bY=bf+tf*d4
 z1={w:v*mid(divdiff(lam(w),L0))for w,v in D.items()}
 B0=max(map(abs,BB(L0)));bZ=B0*bY+gl4(grad_ranks(z1))
 Dtot[name]={'bY':bY,'bZ':bZ,'Dgrad4':d4,'lambda_min':Lmin}
# If true y(t) residual ≤ epsY e^-κt and exact y(0), eY≤t epsY e^-κt.
# true filter initial error δ and z(t) residual epsZ similarly. Uniform bounds
# on all four curves yield joint tensor fee ≤ exact polynomial in epsY,epsZ,δ.
S=2*kappa
Y=Dtot['F']['bY']+Dtot['G']['bY'];Z=Dtot['F']['bZ']+Dtot['G']['bZ']
def fee(ey,ez,de):
 return 2*(Y*de/S + (ey*Z+Y*ez+2*ey*de)/S**2+4*ey*ez/S**3)
target=F('.0002')
# single-budget thresholds and selected simultaneous one-sided sufficient fixed caps
ey0=target*S**2/(2*Z)
ez0=target*S**2/(2*Y)
d0=target*S/(2*Y)
ey=ey0/4;ez=ez0/4;de=d0/4
f=fee(ey,ez,de)
out={'scope':'true a posteriori tensor residual sufficient error budget for chosen first-order comparator curves; actual residuals NOT evaluated',
'kappa':float(kappa),'curve_caps':{k:{i:float(x)for i,x in v.items()}for k,v in Dtot.items()},
'one_at_a_time_error_caps':{'Y_generator_residual':float(ey0),'Z_generator_residual':float(ez0),'Z_filtered_initial':float(d0)},
'joint_trial_sufficient_caps':{'Y_generator_residual':float(ey),'Z_generator_residual':float(ez),'Z_filtered_initial':float(de),'fee':float(f),'strict_target':f<target},
'exact_fee':str(f),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest()}
print(json.dumps(out,indent=2))
