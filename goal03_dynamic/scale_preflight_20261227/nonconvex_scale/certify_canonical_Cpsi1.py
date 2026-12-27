"""Outward physical scalar C·grad ψ1 norm from signed lower ranks and Jensen top rank."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
here=Path(__file__).resolve().parent
def sqrtup(x):
    D=10**24;return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def run():
    z=json.loads((here/'canonical_Cpsi1_outward.json').read_text());a=json.loads((here/'canonical_psi1_interval.json').read_text())
    assert z['contributions']<10**8 and z['convcount']<10**8 and a['maxwidth']<1e-30
    # C++ uses conservative binary64 floor u<1.12e-16, not actual long-double.
    # q reciprocals exact rational input with small error; covariance difference relative condition <150;
    # cL subtracting 123 positive q reciprocals gives abs error <1e-12, relative <1e-11.
    # Each term all products/divisions <=100, error <1e-10 relative; sums <1e8,
    # gamma_N<1.12e-8, two nested sums and signed grouping covered by 1e-7 absolute-sum allowance.
    # Input interval width <1e-30; add 1e-30 to positive envelope and compare signed center with abs.
    # Positive squared masses and hist multiplications/padding use 1e-6.
    upper=F(2929,10**17) # 2.929e-14
    assert z['Gaussian_square_upper']<float(upper)
    mu=sqrtup(upper*F(3116814,1000000))
    out=dict(scope='strict physical passive scalar population norm C grad psi1, conditional actual u remainder unpriced',gaussian_square_upper=str(upper),density_ratio_upper='3.116814',physical_Cpsi1_L2_upper=str(mu),physical_Cpsi1_L2_upper_display=float(mu),contributions=z['contributions'],conversion=z['convcount'])
    (here/'certify_canonical_Cpsi1.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
