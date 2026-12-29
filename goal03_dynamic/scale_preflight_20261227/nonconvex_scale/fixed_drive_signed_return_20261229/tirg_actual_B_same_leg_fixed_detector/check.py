from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parent.parent
sensor=root/'tirg_actual_B_weak_KL_floor/sensor.json'
data=json.loads(sensor.read_text(),parse_float=F)
sigma=F('0.4251917227372341'); mu=F('2.974')
def sqrtup(x,D=10**12):
 return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
p=F(1)
for K in (9,18,45):p*=1/(K+mu)+data['noise'][str(K)]
m2=4*sqrtup(1+sigma*sigma)*sqrtup(F(720))*p
mean=F('0.000004985072388')
kllow=(2*mean)**2/(2*m2)
assert kllow>F('0.00000000498')
print(json.dumps({'scope':'same original B c-leg actual fixed g=.02, h=.004; conditional on archived protected original density/moment rows; no new experiment','witness_mean_lower':float(mean),'witness_second_moment_upper':float(m2),'KL_lower':float(kllow),'exact_KL_lower':str(kllow),'fixed_drive_dependency_sha256':hashlib.sha256((root/'fn_field_R3_B_fixed_drive_bridge/LEDGER.jsonl').read_bytes()).hexdigest()},indent=2))
