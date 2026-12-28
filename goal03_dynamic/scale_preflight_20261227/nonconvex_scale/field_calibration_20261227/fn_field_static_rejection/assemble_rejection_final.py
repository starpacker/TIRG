"""Combine directed weighted loggate norms with signed mean and one-sided rejection.
All source c=2.4 except the same physical static lower from signed density projection.
"""
import json,math
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from mpmath import iv
iv.dps=50;P=Path(__file__).parent;I=iv.mpf
def fi(x):return I(x.numerator)/x.denominator
def up(z):return math.nextafter(float(z.b),math.inf)
def lo(z):return math.nextafter(float(z.a),-math.inf)
def read(n):return json.loads((P/n).read_text())
def outward(x):return I(str(math.nextafter(x,math.inf)))
q=read('HARMONIC_C24.json')
H=[iv.sqrt(outward(q[k]))for k in ('weighted_conditional_mean_square','weighted_linear_noise','weighted_quadratic_noise')]+[I(0)]*4
cvrow=next(r for r in json.loads((P.parent/'fn_field_L4/TAYLOR4_COMPARISON.json').read_text())['rows']if r['target']==2.4)
cv=outward(cvrow['CV_upper']);rho=iv.sqrt(1+cv*cv)
def group(n):
 Z=defaultdict(lambda:I(0))
 for z in read(n)['by_output']:Z[z['noise']]+=outward(z['L2_upper'])**2
 return [iv.sqrt(Z[i])for i in range(7)]
R=group('P4_BOUND.json');S=group('LOCAL_SHIFT_BOUND.json');G=group('SEXTIC_BOUND.json')
base=[a+b for a,b in zip(H,R)]
# Exact signed conditional cross instead of conditional triangle.
cr=fi(F(*read('CONDITIONAL_CROSS.json')['value']))
base[0]=iv.sqrt(H[0]**2+R[0]**2+2*cr)
all0=[a+b+c for a,b,c in zip(base,S,G)]
norm=iv.sqrt(sum(v*v for v in all0));cond=all0[0]
u=fi(F(*read('SIGNED_GATE_MEAN.json')['total']))
# Density projection of reference conditional mean: Eµ T ell_reference >= mean - CV sd.
base_sd=iv.sqrt(base[0]**2-u*u)
signed_base=u-cv*base_sd
s6=read('SEXTIC_BOUND.json')
# Better signed sextic reference mean via direct matching vector chaoses,
# physical transfer of centered conditional source then actual shift.
s6lower=-outward(s6['reference_signed_mean_abs_upper'])-cv*outward(s6['reference_conditional_norm_upper'])-rho*outward(s6['shift_conditional_norm_upper'])
s6lower=max(s6lower.a,(-rho*G[0]).a)
signed_actual=signed_base-rho*S[0]+s6lower
# Tβ≤T+ (-ell)_+; T+=(T+|T|)/2.
# E T+(-ell)_+≤.5 E |T ell|-.25 E T ell +.25 E|T| |E_eta ell|.
rej0=rho*norm/2-signed_actual/4+rho*cond/4
# Remaining harmonic quadratic mean-shift term −h||QE||²/4, projection contract.
wm=read('WEIGHTED_SCALAR.json')
H2=fi(F(1,4000)*(F(1,1000)*82/6)**2)*iv.sqrt(fi(F(*wm['fields']['x']['moment']['12'])))
murow=next(r for r in json.loads((P.parent/'fn_field_L4/SIGNED_T_PROJECTION.json').read_text())['rows']if r['c']==2.4)
mu=I(str(math.nextafter(murow['mu_T_lower'],-math.inf)))
price=rej0+rho*H2
ans=mu-price
out=dict(scope='strict improved actual accepted static T using one-sided loggate weighted polynomial norm; not four step or Gate D',mu_T_lower=lo(mu),source_cv=up(cv),reference_weighted_loggate_L2_upper=up(iv.sqrt(sum(v*v for v in base))),all_except_H2_weighted_L2_upper=up(norm),all_except_H2_conditional_mean_norm_upper=up(cond),
 signed_reference_mean_lower=lo(signed_base),actual_signed_mean_without_H2_lower=lo(signed_actual),H2_weighted_L2_upper=up(H2),one_sided_rejection_price_upper=up(price),accepted_T_lower=lo(ans))
print(out,flush=True);(P/'ACCEPTED_T_FINAL.json').write_text(json.dumps(out,indent=2)+'\n')
