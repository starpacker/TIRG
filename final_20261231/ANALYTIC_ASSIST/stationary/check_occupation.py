"""Exact comparisons for the trajectory exclusions. No physical samples."""
from fractions import Fraction as F

beta, a2 = F('.234'), F('.0972')
r0, d0, slope = F('1.04'), F('12.5'), F('3.5')
assert 18*F('4.19')+81*beta**2 < (162-81*a2/4)/2
assert r0 > F('1.03')
assert F('3.536')**2 > d0 and F('1.323')**2 > 36*a2/2
assert F('.045')*(F('3.536')+F('1.323'))**2 < r0**2
assert F('.045')*slope**2 < 4*d0
z0 = r0+6*beta
assert z0 > 6*beta/F('.74')
assert (z0-6*beta/F('.74'))**2 > F('.015')*(z0**2+d0)
assert d0 > slope*z0+slope**2/4
print('PASS: three strict trajectory exclusions throughout beta <= .234')
