"""Rational checks for the radial reflection argument. No trajectory integration."""
from fractions import Fraction as F

s = F('.066')
beta = F('.234')
delta = 9 - 6 * F('.18')**2 * 3 / s
c = (1 - (3*s)**2 / (1 - 3*s))/72
r2 = delta/(2*s*c)
if not (0 < 3*s < 1 and delta > 0 and c > 0 and beta/c < 25
        and 90 < r2 < 100 and beta-delta < (c*(1-2*s)-F('.005'))*100
        and c*(1-2*s) > F('.005') and 1/(16*c) < F('4.732')):
    raise ArithmeticError('reflection drift or tail')
print('PASS reflection: 1/(16c) =', 1/(16*c), '< 4.732, switch radius squared in (90,100).')
