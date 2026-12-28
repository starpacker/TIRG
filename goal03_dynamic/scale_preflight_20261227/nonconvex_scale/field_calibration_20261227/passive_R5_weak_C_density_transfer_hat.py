"""Directed actual B weak C static signed mean for binary passive model, decimal
Gaussian polynomial reference. Price covariance and generator parameter mismatch.
No inverse cross residual is included."""
from fractions import Fraction as F
from mpmath import iv
from math import nextafter,inf
from pathlib import Path
import json
iv.dps=60;I=iv.mpf;P=Path(__file__).parent
def q(x):return I(x.numerator)/x.denominator
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
def U(x):return I(str(nextafter(float(x),inf)))
m=F('2.9078145815721927');mb=F(6547816333015511,2251799813685248);r=F('-1.9815948315247183');rb=F(-4462154872427011,2251799813685248);u=F(5,3);ub=F(7505999378950827,4503599627370496)
K=[9*(i*i+j*j+k*k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25];N=len(K);assert mb>=m
ratio=iv.exp(sum(iv.ln(q((F(k)+mb)/(F(k)+m)))/2 for k in K)) # sup dν_b/dν_decimal
d=json.loads((P/'fn_field_R5_primal/DENSITY_P2_HAT_1000.json').read_text());assert F(d['target'])==mb
D=U(d['Lp_density_upper'])*iv.sqrt(ratio);CV=iv.sqrt(D*D-1)
S=sum(1/(F(k)+m)for k in K);ell=m-r-u*S/2
C=json.loads((P/'R5_PASSIVE_WEAK_C_GAUSSIAN_EXACT.json').read_text())['rows'];orig={(z['held'],z['pair']):z for z in C}
# Precomputed exact Gaussian unit-drive L2 moment bounds from earlier transfer:
# unit fees <=1.91e-16 at D=1.3424, thus use conservative 1e-12.
res=[]
for z in json.loads((P/'R5_PASSIVE_WEAK_C_POISSON_SYM_NATIVE.json').read_text())['rows']:
 key=z['held'],z['pair'];o=orig[key];sd=U(z['residual_sd_upper']);low,high=z['corrected_mean_interval']
 # ||x·∇φ_n||₂ <= (n+sqrt(N n(n−1)))||φ_n||₂ with ||φ_n||≤||C_n||/(n m).
 nx=sum((I(n)+iv.sqrt(I(N*n*(n-1))))*iv.sqrt(U(v))/q(n*m)for n,v in ((int(k),x)for k,x in o['variance_by_degree'].items()))
 dmean=max(abs(o['mean_lower']-high),abs(o['mean_upper']-low))+1e-12
 cub= q(F(6,1)/u)*(U(dmean)+sd+q(abs(ell))*nx)
 fee=D*(q(abs(rb-r)+abs(ub-u)*S/2)*nx+q(abs(ub-u)/6)*cub)+I('1e-12')
 e=CV*sd+fee
 res.append(dict(held=key[0],pair=key[1],actual_C_interval=[lo(I(str(low))-e),up(I(str(high))+e)],generator_parameter_plus_drive_fee_upper=up(fee),density_covariance_sup=up(ratio),density_L2_upper=up(D),density_CV_upper=up(CV),residual_sd_upper=z['residual_sd_upper']))
 print(res[-1],flush=True)
(P/'R5_PASSIVE_WEAK_C_ACTUAL_TRANSFER_HAT.json').write_text(json.dumps(dict(scope='actual binary even passive R5 static sign of C only, inverse residual cross term unpriced, guarded native overlap and directed matched density',rows=res),indent=2)+'\n')
