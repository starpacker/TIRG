"""Pathwise angular thresholds. Exact arithmetic only."""
from fractions import Fraction as F
s=F('.065')
g=1-s
c=(1-4*s)/6
assert (9-6*F('.0972')/s)*g > c*s*F('.29')
for lam in (9,16,24):
    sigma=F('.35') if lam==9 else F('.0072')*lam
    price=g*(sigma-F('.001')/c)/lam
    assert price>(F('.035') if lam==9 else F('.006'))
    print('path lower, lambda',lam,price)

