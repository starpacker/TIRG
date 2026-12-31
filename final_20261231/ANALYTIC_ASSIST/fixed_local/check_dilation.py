"""Exact estimates in DILATION_ZH.md and MOVING_ZH.md. No stochastic model runs."""
from fractions import Fraction as F
from math import factorial


def atan_bounds(q):
    # Alternating Taylor sum up to j=7 gives a lower bound.
    s = sum(F((-1)**j, (2*j+1) * q**(2*j+1)) for j in range(8))
    return s, s + F(1, 17 * q**17)


def check():
    d = F(5, 6)
    lo, hi = F(314159, 100000), F(314160, 100000)
    a, b = atan_bounds(5)
    c, e = atan_bounds(239)
    assert lo < 16*a-4*e < 16*b-4*c < hi
    inner = F(0)
    for j in range(1, 9):
        coeff = F((-1)**j * ((2 if j <= 7 else 0) - 4**j), factorial(2*j))
        inner += coeff * (lo if coeff > 0 else hi)**(2*j-2) / (2*j-2+d)
    tail = 2 / ((2-d) * lo**2) + 2 / lo**3
    assert inner - tail > F(1, 60)
    assert (3 - d)/4 == F(13, 24)
    assert (3 - d)/8 == F(13, 48)
    assert (3 - d)/8 < F(6, 11)
    print('Certified normalized radial margin > 1/60.')
    print('Conditional pointwise RMS exponent: 13/24, moving exponent: 13/48.')


if __name__ == '__main__':
    check()
