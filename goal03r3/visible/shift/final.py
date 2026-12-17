"""Run as a separate process after the weakdual certificate is complete."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
from improve import price,R
sys.path.insert(0,str(here.parents[1]/'weakdual'))
import certificate as weakdual

def t4_units(u):
    # joint supplies an upper RMS as a Fraction, before the cap transfer.
    return R(u.numerator**2*10**9)/u.denominator**2

def final():
    assert Path(weakdual.__file__).resolve()==here.parents[1]/'weakdual/certificate.py'
    odd,even=weakdual.joint()
    assert even>=0 and odd>=0
    e,o=t4_units(even),t4_units(odd)
    print('T4 mean square upper, even and odd times 1e9',e.b,o.b)
    k,I=price(e,o)
    print('conditional interval upper kappa and KL',k.b,I.b)
    return k,I
if __name__=='__main__':final()
