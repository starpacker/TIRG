"""Exact affine majorant and Schur determinant in ADAPTIVE_ZH.md."""
from fractions import Fraction as F


def slack(t):
    b = (F("12.5") + F("3.5") * t) / 36
    x = F(".590") + F(".083") * t
    y = F(".442")
    u = F(".001944")
    d = (F("1.04") + t) / 6
    lam = F("6.57") * F(".93")**2 - F(".234")
    eps = F(".003")
    rhs = b + 2*(b+u)/F(".76") + 2*(b+2*y*x+y*y+u)/F(".9976")
    return 4*(d-eps)*(lam-eps) - rhs


assert F(".590")**2 >= F("12.5") / 36
assert 2 * F(".590") * F(".083") >= F("3.5") / 36
assert F(".442")**2 > 4 * 3 * F(".18")**2 / 2
assert F(".001944") == 4 * 3 * F(".18")**2 * F(".1")**2 / 2
assert F("9") - 6 * 3 * F(".18")**2 / F(".24") == F("6.57")
assert F(".9976") == 1 - F(".24") * F(".1")**2
assert slack(0) > 0 and slack(11) > slack(0)
print("PASS: affine slack at 0 and 11 =", slack(0), slack(11))
