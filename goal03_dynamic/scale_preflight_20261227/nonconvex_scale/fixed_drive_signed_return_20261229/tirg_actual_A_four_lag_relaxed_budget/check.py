from fractions import Fraction as F
from math import isqrt
import json
def sqrtup(x,D=10**15):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
sigma=sqrtup(F('0.6181'));density=sqrtup(F('9.665'))
s_bound=F('2.256')
nu_bound=F('46.685377')+F('270.124612')+F('352.011')
assert nu_bound<F('668.822')
M=F('.015');N=F('.00027');J=F('.25');mean_loss=F('.10')
fee=mean_loss+sigma*J+density*(s_bound*M+nu_bound*N)
assert fee<F('.9749')
out={'scope':'actual sufficient corrected Peano residual thresholds, not verified real trial residuals',
 'total_nu_trial_error_upper':float(nu_bound),'score_error_L2_upper':float(s_bound),
 'center_lower':-float(mean_loss),'std_J_c_upper':float(J),'std_M_upper':float(M),'std_N_upper':float(N),
 'worst_negative_fee':float(fee),'strict_remaining_margin_to_curvature':float(F('.9749')-fee),
 'exact_guard':fee<F('.9749'),'exact_fee':str(fee)}
print(json.dumps(out,indent=2))
