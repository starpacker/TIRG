from fractions import Fraction as Q
from pathlib import Path
import json
root=Path(__file__).resolve().parent.parent
d=root/'fn_field_R3_A_r1_peano'
c=json.loads((d/'CENTER_LEDGER.json').read_text())
n1=json.loads((d/'TENSOR_LEDGER.json').read_text())
# Explicit outward bounds for exact coefficient midpoint product and interval rounding.
assert Q(c['mean_exact'])>=-Q('.000047143')+Q('1e-15')
assert Q(c['variance_exact'])<(Q('.070152')-Q('1e-15'))**2
assert Q(n1['N1_gamma']['variance_exact'])<(Q('.007119181')-Q('1e-15'))**2
# sqrt bounds exact rational verified
chi=Q('.7861946330');rho=Q('3.108858312')
assert chi**2>Q('.6181')
assert rho**2>Q('9.665')
base=Q('.000047143')+chi*Q('.070152')+Q('2.256')*rho*Q('.007119181')
fee=Q('.25')+Q('17.614')*Q('.020')+Q('1204.929')*Q('.0002')
margin=Q('.9749')-base-fee
assert margin>Q('.02650')
h=Q(1,250);r=50*h
d1=[Q(x,12) for x in [-25,48,-36,16,-3]]
d2=[Q(x,12) for x in [35,-104,114,-56,11]]
w=[u-2*r*v for u,v in zip(d2,d1)]
def eup(x):
 terms=[Q(1)]
 for n in range(1,41):terms.append(terms[-1]*x/n)
 return sum(terms)+terms[-1]*x/41/(1-x/42)
L=sum(abs(w[n])*eup(n*r) for n in range(1,5))
lower=h*h*margin/L
print(json.dumps({'scope':'strict sufficient actual tensor difference budget, not achieved by true dynamics','reference_loss_upper':float(base),'required_true_difference_fees':{'E_abs_delta2':.25,'sd_mu_delta1':.020,'sd_mu_delta0':.0002},'total_delta_fee_upper':float(fee),'actual_R_lower_if_pass':-float(base+fee),'curvature_margin_if_pass':float(margin),'conditional_lower_max_lag_coefficient':float(lower),'Lr_upper':float(L)},indent=2))
