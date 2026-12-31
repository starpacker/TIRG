"""Verify elementary exponent absorptions. No physical data."""
from fractions import Fraction as F


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


alpha = F(13,36)
r = 1+alpha/2
check(F(13,24)/3==alpha/2, 'point amplitude')
check(F(7,4)*r > 2 and r+F(1,2)>2-alpha, 'absorption conditions')
check(min(F(7,4)*r-alpha, r+1-alpha, F(7,4)*r,
          r+F(1,2), 1+r, 2-alpha, F(2)) == 2-alpha, 'all exponents')
check(2-(1-alpha/2)==r==F(85,72), 'unconditional power')
check((2+alpha)/3==F(85,108)<1, 'third moment alternative')
print('PASS: zero-mode current lower exponents 85/72 and conditional 85/108.')
