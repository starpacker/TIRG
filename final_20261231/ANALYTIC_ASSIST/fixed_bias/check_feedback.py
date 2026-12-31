"""Exact checks for FEEDBACK_ZH. The stochastic estimates are analytic."""
from fractions import Fraction as F

b = F('.234')
a2 = 3 * F('.18')**2
s = F('.065')
g = 1 - s
c = (1 - 4*s) / 6
loss = F('.001')
margin = F('.798')
diag = margin / 6 - loss
cold = (c*(6*b + margin) - b - loss) / c
space = (9 - 6*a2/s)*g/c
assert diag == F('.132') and 6*c < 1
assert cold > F('.29') and F('.29')*g > F('.27')
assert space > F('.20')
print('diagonal, G deficit, gradient lower coefficients:', diag, cold, space)

