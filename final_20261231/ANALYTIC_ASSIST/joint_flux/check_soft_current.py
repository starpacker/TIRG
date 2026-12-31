"""Rational checks of the soft triad current bounds. No sampling or model integration."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def dot(x, y):
    return sum(s*t for s, t in zip(x, y))


def pair(x, y):
    return tuple(s+t for s, t in zip(x, y))


def neg(x):
    return tuple(-s for s in x)


def norm(x):
    return dot(x, x)


for x, y in product(product(range(-1, 2), repeat=3), repeat=2):
    z = neg(pair(x, y))
    # X mode x, h mode y. Active derivative H: x.(x+y);
    # its transpose H_*: -x.y. Factor 2a suppressed.
    check(dot(x, pair(x, y))+dot(x, y)==norm(pair(x, y))-norm(y), 'curl')
    h = Counter()
    for k in [x, y, z]:
        h[k] += F(1, 2)
        h[neg(k)] += F(1, 2)
    htwo, hthree = sum(t*t for t in h.values()), sum(
        h[i]*h[j]*h[neg(pair(i, j))] for i, j in product(h, repeat=2))
    check(1 <= htwo <= 9 and hthree >= F(1, 8), 'triad coefficients')
    check(hthree**2 >= htwo**3*F(1, 216)**2, 'triad normalization')
check((F(1, 3)-F(1, 12))**2-F(1, 12)**2==F(1, 18), 'shell weight')
a = F(13, 36)
r = 1+a/2
check((1-a)/2>F(1, 4) and r < F(5, 4), 'absorption')
check(2*r==F(85, 36) and 2*(2+a)/3==F(85, 54), 'integral exponents')
# L^dagger j_h = -LB + D div_rho(2H-Hstar).
# Coordinates D div H, b.H, D S.H, D div Hstar, D S.Hstar.
LdB = (1, -1, 2, 0, 0)
DLdS = (0, 0, 0, 1, 1)
LB = (1, 1, 0, 0, 0)
check(tuple(p-q+r for p, q, r in zip(LdB, DLdS, LB))==(2, 0, 2, -1, -1), 'reverse drift')
print('PASS: soft triad current witnesses and static-to-integrated powers.')
