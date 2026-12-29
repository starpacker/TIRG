from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
import json,hashlib
root=Path(__file__).resolve().parent
src=root/'first_source.py';e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
norm=e['norm'];orb=e['orb'];n1=json.loads((root/'TENSOR_N1_ROWS.json').read_text());n2=json.loads((root/'N2_ROWS.json').read_text())
A={tuple(tuple(k)for k in r['word']):F(r['coef'])for r in n1}
B={tuple(tuple(k)for k in w):F(v)for w,v in n2}
# orbit size without full canonical minimum; still 45k*48 moderately cheap.
from functools import lru_cache
rots=e['rots']
def orbit_size(w):
 return len({tuple(sorted(tuple(sg[j]*k[ix[j]]for j in range(3))for k in w))for ix,sg in rots})
def sqrtup(x,D=10**14):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
z1=F(0);cross=F(0)
for w,v in A.items():
 if not w:continue
 q=norm(w)/orbit_size(w);z1+=v*v*q;cross+=v*B.get(w,F(0))*q
z2=F(json.loads((root/'SECOND_TENSOR.json').read_text())['exact_var'])
comb=z1+2*cross+z2
rho=sqrtup(F('9.665'));a=sqrtup(z1);b=sqrtup(z2);dc=F('.000021524726325')
budget=F('.00024');rem=rho*(budget-b-dc)
out={'scope':'exact Gaussian second Fréchet coefficients combined; actual third+ remainder unpaid','N1_gamma_sd':float(a),'N2_gamma_sd':float(b),'N1_plus_N2_gamma_sd':float(sqrtup(comb)),'cross_covariance_exact':str(cross),'N1_plus_N2_actual_mu_transfer_upper':float(rho*sqrtup(comb)),
'corrected_tensor_known_second_order_gamma_sd_triangle_upper':float(b+dc),'corrected_known_second_order_actual_mu_upper':float(rho*(b+dc)),'remaining_actual_mu_centered_N3plus_target_under_.00024_budget':float(rem),'exact_target':str(rem),'N2_rows_sha256':hashlib.sha256((root/'N2_ROWS.json').read_bytes()).hexdigest()}
print(json.dumps(out,indent=2))
