from fractions import Fraction as F
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parent.parent
sensor=Path(__file__).resolve().parent/'sensor.json'
data=json.loads(sensor.read_text(),parse_float=F)
D=F(9665,1000);m=F(5,2)
prod=F(1)
for K in [9,18,45]:prod*=1/(K+m)+data['noise'][str(K)]
# Independent circular Gaussian camera noise; true passive comparator marginal
# sixth moments <= 6D*(s_k+nu_k)^3. Reversal invariant T².
T2upper=24*D*prod
Jabs=F('0.000013338') # from strict actual integrated pure-J interval
contrast_slope=4*Jabs
KLco=contrast_slope**2/(2*T2upper)
assert KLco>F('0.0000000668')
out={'scope':'actual original B noisy adjacent pair, original physical beta weak KL lower (liminf per amplitude squared), five-frame KL by data processing',
 'true_bound_witness_second_moment':float(T2upper),'true_bound_contrast_derivative_abs':float(contrast_slope),
 'KL_weak_coefficient_strict_lower':float(KLco),'exact_rational_lower':str(KLco),
 'sensor_dependency_SHA256':hashlib.sha256(sensor.read_bytes()).hexdigest(),
 'signed_current_dependency_SHA256':hashlib.sha256((root/'tirg_actual_B_finite_gap_hodge_bridge/LEDGER.json').read_bytes()).hexdigest()}
print(json.dumps(out,indent=2))
