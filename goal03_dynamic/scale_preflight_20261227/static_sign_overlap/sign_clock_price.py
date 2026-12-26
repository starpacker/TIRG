"""Transfer improved static sign overlap to finite forward path sign and log-mean midpoint."""
import json
from fractions import Fraction as F
from pathlib import Path
from math import ceil
here=Path(__file__).resolve().parent
p=json.load(open(here/'reference_even_partition.json'))
J=F(p['actual_static_J_upper']);Jpath=F(p['actual_forward_full_path_sign_J_upper'])
fullJ=F(json.load(open(here.parent/'centered_mass_gauge/gauge_price.json'))['full_single_sign_J_upper'])
# H²(P_sigma,Q_sigma) <= I_full/2 via x atanh(x)>=2(1-sqrt(1-x²)); m-g deficit <= I_full/4.
# midpoint tau² under arithmetic time mixture <= sign posterior second + 4 mean deficit.
def up(v):return str(F(ceil(v*10**24),10**24))
out=dict(scope='original centered true finite drive, sign-posterior and geometric midpoint; no camera KL endpoint',static_sign_J_upper=up(J),forward_sign_J_upper=up(Jpath),arithmetic_mixture_sign_J_upper=up(Jpath),branch_time_J_upper=up(fullJ),geometric_deficit_upper=up(fullJ/2),midpoint_tau_second_upper=up(Jpath+2*fullJ))
(here/'sign_clock_price.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
