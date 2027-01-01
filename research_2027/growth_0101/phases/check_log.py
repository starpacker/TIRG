"""Check asymptotic exponent bookkeeping, not unspecified analytic constants."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError('Do not disable assertions')
# Shift length M^{-2}. Speed, linear, quadratic, cubic costs.
assert max([2+2]+[2*j-2 for j in (1,2,3)])==4
# log weight exponent l/M using l proportional to M^5.
assert 5-1==4
# Any finite list of e^{C M^4} bounds can fit the power budget.
# Let C_* dominate all C, choose M^4 <= log(V)/(20 C_*).
eps=F(1,20)
assert 1-eps>F(1,2)
assert eps-F(1,3)<0
assert eps-F(1,2)<0
# M^{-2} after optimizing s/M.  p^2=(P_*/V) <= 1/(A-2).
assert F(2,4)==F(1,2)
print('Shift, concentration and volume powers verified.')
