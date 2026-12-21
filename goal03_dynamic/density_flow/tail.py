"""Rational part of the truncated gradient fourth-moment inequality."""
from fractions import Fraction as F
from math import factorial,ceil
import json
assert __debug__
def show(x):
    a=ceil(x*10**12)
    return str(a//10**12)+'.'+str(a%10**12).zfill(12)
def run():
    u=F('1.165')
    s=sum((-1)**k*u**(2*k+1)/factorial(2*k+1) for k in range(8))
    assert 0<u<3 and u*u<6 and s>0
    L=9/s
    C=540*u**2/s**4
    assert L<F('9.8') and C<1029
    return dict(u=str(u),sine_lower=str(s),cutoff_per_M_upper=show(L),C_upper=show(C),
                single_mode_necessary_C=243,samples=0)
if __name__=='__main__':print(json.dumps(run(),indent=1))
