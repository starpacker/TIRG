"""Rational replay of the removed shell cost and the collective polynomial identities."""
from fractions import Fraction as F
from sympy import Rational, symbols, expand

assert F("4.218456") - 18 * F(4, 3) * F(22, 7) * F(".01") ** 3 > F("4.216")
a2 = 3 * F(".18") ** 2
assert a2 < F(".312") ** 2 and F(9, 2)*a2 + F(15, 4)*F(".312") < 2
assert F("5") + F(".434")*20 - (F(1, 18)-a2/72-F(".01"))*400 < 0
assert 2*(F(1, 18)-a2/72-F(".01"))*20 > F(".434")
assert F(9, 2)**2*2 <= 41

c, x, y, r, m1, m3, m4 = symbols("c x y r m1 m3 m4")
u = Rational(3, 2)
lhs = m4 + 3*c*m3 + 3*c**2*r - Rational(3,4)*r*(r+2*c*m1+c**2)
rhs = m4 + 2*u*c*m3 + u**2*c**2*r - (r+u*c*m1)**2 + (r/2+u*c*m1)**2
assert expand(lhs-rhs) == 0
assert expand(x*((c+x+y)**3 - (c+y)**3)
              - x**2*((c+x)**2 + (c+x)*c + c**2 + 3*y**2 + 3*y*(x+2*c))) == 0
A, B, K, a = symbols("A B K a")
assert expand(A**2/36 + B**2/4 + A*B/6 - (A+3*B)**2/36) == 0
assert expand(A**2/72 + 9*a**2*K**2/2 - a*A*K/2 - (A-18*a*K)**2/72) == 0
assert F(1,18)-F(1,36)-F(1,72) == F(1,72)
assert F(2)-F(3,2)==F(1,2)
print("PASS: shell cost, radial bound, low-block secant, active square, residual sign")
