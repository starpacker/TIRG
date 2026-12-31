"""Exact arithmetic only. No data, trajectory generation or physical integration."""
from fractions import Fraction as F

n, beta, a2 = F('4.2'), F('.234'), F('.0972')
a_up = F('.312')
assert a2 < a_up**2
lam = (9-6*a2/F('.15'))/16-beta
assert lam == F('.0855') and lam > 0
assert n+beta*12 < 12**2/F(18)
assert 12/F(9) > beta
assert n+beta*12 < 9-9*a2/8
assert n+beta*12 < F(256,36) and 9-9*a2/4 > 0
q_up = 18*(n+beta*12+a_up*16/2)
assert q_up < 172 < F('13.12')**2
cross = (F('13.12')/6+2*a_up)**2+4*a2/3
assert cross < 130*F('.85')*lam
print("PASS: high contraction, stationary moments, and rank-normalized filter residual bound")

