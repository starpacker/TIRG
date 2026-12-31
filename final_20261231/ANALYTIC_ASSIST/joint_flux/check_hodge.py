"""Exact deterministic checks for HODGE_ZH. No physical integration."""
from fractions import Fraction as F


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def ball_weight(h):
    return h**4*(5-h)/5


# Both factors are nonnegative and monotone in opposite directions.
peak = max(F(i+1,1000)**2 * ball_weight(1-F(i,2000)) for i in range(1000))
require(peak < F('.077'), 'upper frequency weight')
require(ball_weight(F(1,2)) == F('.05625'), 'lower frequency weight')
require(F('12.5') + F('3.5')*(F('6.1')-6*F('.15625')-F('1.04')) < 27,
        'variance of squared field')
require((F('5.4')+F('.778'))/(4*F('3.14159')/3) < F('1.22')**2, 'score')
u = F('.056')*F('.345')
require(F('5.468')**2 < 36-F('6.1'), 'clipping denominator')
require(F('.08')*27 < (2*(6+F('5.468'))*F('.0641'))**2, 'clipping loss')
require(F('.0641')**2 < u < F('.1391')**2, 'lower square-root monotonicity')
gap = ((u-F('.0641')*F('.1391'))/(1+6*F('1.22')))**2
require(gap > F('1.5e-6') and F('.0972')*gap > F('1.45e-7'), 'positive current')
print('PASS: Hodge curl peak < .077, active projected variance loses >1.5e-6.')
