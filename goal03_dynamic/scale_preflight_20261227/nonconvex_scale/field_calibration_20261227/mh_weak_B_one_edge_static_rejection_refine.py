"""Update the strict original one-edge ledger with the new signed static rejection bound."""
import json,math
from pathlib import Path
from mpmath import iv
iv.dps=50;I=iv.mpf;P=Path(__file__).parent
def read(n):return json.loads((P/n).read_text())
def lo(x):return math.nextafter(float(x.a),-math.inf)
def up(x):return math.nextafter(float(x.b),math.inf)
def low(x):return I(str(math.nextafter(x,-math.inf)))
def high(x):return I(str(math.nextafter(x,math.inf)))
s=read('fn_field_static_rejection/ACCEPTED_T_FINAL.json')
old=read('MH_WEAK_B_GATE_ONE_EDGE_L4_REFINE.json')
T=low(s['accepted_T_lower'])
J=T+low(old['reference_gate_lower'])-high(old['real_remainder_budget'])-high(old['cross_price'])
ref4=I('.004')*J
# Independent signed dual correction lower (-0.7220493 micro units, rounded away from zero).
dual=-I('.000000722050')
remain=ref4+dual
out=dict(scope='strict original accepted one-edge reference-lag weighted B certificate and signed four-step dual correction partial ledger; not actual four-step response nor Gate D',accepted_T_lower=lo(T),J_over_h_lower=lo(J),reference_four_J_lower=lo(ref4),signed_dual_correction_lower=lo(dual),remaining_positive_partial_budget=lo(remain),unpaid=['actual dual propagation residual','quadratic/cross primal residual','actual prepared source and terminal witness defect'])
print(out);(P/'MH_WEAK_B_ONE_EDGE_STATIC_REJECTION_REFINE.json').write_text(json.dumps(out,indent=2)+'\n')
