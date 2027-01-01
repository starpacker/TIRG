"""Audit (3)-(5) with exact polynomial expectations, G equal to the whole space.

The model here is a density and a test vector chosen to check integration by
parts. No stationary dynamical equation for this test density is assumed.
"""

from itertools import product
from math import prod

from sympy import Matrix, Poly, Rational, diff, factorial2, symbols

y1, y2, z = symbols("y1 y2 z")
y = Matrix((y1, y2))
j = Matrix((1, y2))
a = Matrix((1 - y1*y2, y1))
b = Matrix((y2, -1))
assert (j.dot(a) - 1).expand() == 0 and j.dot(b) == 0


def mean(poly):
    """y1, y2, z are independent standard normal variables."""
    return sum(c * prod(factorial2(d - 1) for d in degrees)
               for degrees, c in Poly(poly, y1, y2, z).terms()
               if not any(d % 2 for d in degrees))


def verify(volume, scale, slope):
    D = Rational(1, volume)
    m = 3 + slope*(y1 + y2**2) + y1*y2
    h = scale*z
    x = m + h
    # Differentiate log rho(x,y) at fixed x before substituting x = m+h.
    score = -y + Matrix([diff(m, t) for t in y])*h/scale**2
    score_c = score + y
    div = sum(diff(f, t) for f, t in zip(j, y))
    Z = div + j.dot(score)
    zeta = div - j.dot(y)
    drift_c = a*h + b*(x**2 - m**2 - scale**2)
    v = j.dot(drift_c - D*score_c).expand()
    H = volume*mean(h**2)
    corr = mean((m - mean(m))*zeta)
    assert corr == -3*slope
    assert mean((x - mean(x))*Z) == 0
    assert mean(h*j.dot(score_c)) == -corr
    assert mean(h*Z) == -corr
    assert volume*mean(h*v) == H + corr
    assert volume*mean(v**2) == H + 2*corr + D*mean(j.dot(score_c)**2)


if __name__ == "__main__":
    cases = list(product((1, 19, 4096), (Rational(1, 5), 1, 3),
                         (-3, -1, 0, 2, 5)))
    for case in cases:
        verify(*case)
    print(f"PASS: {len(cases)} exact signed score and projection tests")
