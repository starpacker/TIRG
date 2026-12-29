from fractions import Fraction as F
from pathlib import Path
import json
from check import means,sigma,Q,T,gapA,rt,up,D_B,D_union,pB,pUnion,pB_lower
here=Path(__file__).resolve().parent
v=json.loads((here/'ORBIT_RESULT.json').read_text())
Bmean=means[0]+means[1]+means[3]
Umean=Bmean+means[2]
dB=2*(Bmean+sigma*rt(F(v['B']['variance_upper'])))
dU=2*(Umean+sigma*rt(F(v['union']['variance_upper'])))
assert dB<D_B and dU<D_union
p2B=(1/Q+T/2)*dB;p2U=(1/Q+T/2)*dU
out={'old_B_comparison_variance':up(F('0.104950900288398600')-Bmean**2),'new_orbit_B_variance_upper':up(F(v['B']['variance_upper'])),
 'new_orbit_union_variance_upper':up(F(v['union']['variance_upper'])),
 'new_true_B_drift2_upper':up(dB),'new_true_union_drift2_upper':up(dU),
 'new_pB_squared_upper':up(p2B),'previous_pB_squared_upper':up(pB),
 'new_pUnion_squared_upper':up(p2U),'previous_pUnion_squared_upper':up(pUnion),
 'new_static_union_squared_upper':up(dU/Q),
 'new_union_synergy_upper_vs_inherited_B_lower':up(p2U-pB_lower),
 'new_static_A_odd_variance_upper':up(dU/(4*gapA))}
print(json.dumps(out,indent=2))
