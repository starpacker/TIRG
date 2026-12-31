"""Independent exact checks of the projected coefficient and radial cancellation."""
from fractions import Fraction as F
from itertools import product

a2 = F('.0972')
assert (18-6*a2)*F('.344') == F('5.9913792')
assert (18-6*a2)*F('.344')+F('.8')**2/6 > F('6.098')
for b,z,n,g,h,aI,Q in product(map(F, ['-.17','0','.234']), repeat=7):
    # aI stands for a*integral(X |grad X|^2), h for norm(B)^2
    scalar = 2*n+6*b*b-Q/9+(h+z*z)/6-2*aI
    radial = 2*n-18*g+2*b*z-Q/9+2*aI
    lam = 18*g+h/6-4*aI
    assert lam + (z-6*b)**2/6 + radial == scalar
print('PASS: radial gauge, projected Ward floor 5.9913792 and unweighted floor > 6.098')

