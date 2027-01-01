"""Finite exact checks for TIME_ZH.md. No physical simulation or data."""
from fractions import Fraction as Q
from itertools import product

for x,d in product(map(Q,range(-5,6)), repeat=2):
    r = (x+d)**4 - x**4 - 4*x**3*d
    assert r - d**4/3 == 6*d**2*(x+d/3)**2

# Stationary cancellation underlying (3) after denoting
# A0.b0 = -J0, E||bt||^2 = E||b0||^2, B = b+A.
for j, b0bt, b2, a0bt in product(range(-3,4), repeat=4):
    btb_t = b2 - j
    b0b_t = b0bt + a0bt
    assert j + a0bt + (btb_t - b0b_t) == b2 - b0bt

# Conversion from the active modulus Z**(1/4) to susceptibility.
alpha = Q(1,3)
assert 1 + (1+alpha)/4 == 1+alpha
theta = (alpha/2)/(1+alpha/2)
assert theta == Q(1,7)
force = 2/(2-theta)
assert force == Q(14,13)
prediction_power = (1+force/2)/2
assert (1-prediction_power,prediction_power) == (Q(3,13),Q(10,13))
print("OK: quartic remainder, stationary cancellation, time and volume powers")
