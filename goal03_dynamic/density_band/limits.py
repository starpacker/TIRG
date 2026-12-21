"""Outward implication in the same normalization as the 80-term control table."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json
assert __debug__
home=Path(__file__).resolve().parent
def read(s):return json.loads((home.parent/(s+'.json')).read_bytes())
def floor(t,p=18):
    n=t*10**p//1
    return ('-' if n<0 else '')+str(abs(n)//10**p)+'.'+str(abs(n)%10**p).zfill(p)
def upper(t):return str(-F(floor(-t))) if t<0 else floor(t+F(1,10**18))
def root(t):return F(isqrt(10**48*t.numerator//t.denominator)+1,10**24)
def result():
    x=read('density_band/checked')
    y=read('density_band/exact')
    z=x['factor']
    assert x['gram']['matrix_sha256']==y['matrix_sha256']
    assert y['limit']==z['limit']==2**58 and y['denominator']==z['denominator']==2**70
    assert max(y['row_max'],z['max_row'])<2**58
    I=F(read('density_gauge/checked')['I_upper'])
    r=x['source']
    R,C=r['R'],F(r['C'])
    assert (R,C,r['n'])==(133,F('1.02'),3889) and R>I
    Z=C*R/(R-I)
    J=Z*I
    b=read('density_select/refitted')
    assert J<F(b['success_if_ZI_below'])
    p=F(b['partial_lower'])
    assert p==10**6*F(read('signed_caps/checked')['additional']['72']['partial_lower'])
    lower=F(b['margin_lower'])-F(b['sobolev'])*root(J)
    assert lower>F('.3635634637519')
    shift=10**6*F(read('signed_caps/checked')['ordinary']['partial_lower'])-p
    return dict(I_upper=str(I),Z_upper=upper(Z),energy_upper=upper(J),
                sigma_upper=upper(root(Z-1)),F_unit='1e-6',
                residual_magnitude_upper=upper(F(b['sobolev'])*root(J)),
                selected_plus_J6_lower=floor(lower),without_extra_lower=floor(lower+shift),
                static_remaining=True,dynamic_remaining=True,full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(result(),indent=1))
