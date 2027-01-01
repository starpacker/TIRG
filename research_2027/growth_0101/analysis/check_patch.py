"""Deterministic checks for PATCH (no M1 samples)."""
from fractions import Fraction as Q
from itertools import product
from sympy import symbols, diff, expand, log, exp

Y, m, y, t, u, a, v = symbols("Y m y t u a v")
B = Y + m
drift = lambda X, d: -X**3/18 + a*d**2
assert expand(drift(B, t) - drift(B+y, t+u)
              - (B*B*y/6 + B*y*y/6 + y**3/18 - 2*a*t*u - a*u*u)) == 0
e, l, z, w = symbols("e l z w")
g = log((exp(l*(z+t*e))+exp(l*(w+v*e)))/2)/l
assert (diff(g, e).subs(e, 0) -
        (exp(l*z)*t+exp(l*w)*v)/(exp(l*z)+exp(l*w))).simplify() == 0

# For Z >= 16 max(|m|,|y|), Jensen gives B_* / Z^2 >= 1/12.
assert ((1-Q(1,16))**2-Q(1,16)*(1+Q(1,16)))/6 > Q(1,12)
# Weighted Young step and zero-coordinate secant.
A, c, q, beta = symbols("A c q beta")
b = lambda z: (beta-A/6)*z-z**3/18
assert expand(b(q)-b(c)+(q-c)*(A/6-beta+(q*q+q*c+c*c)/18)) == 0
assert expand((q*q+q*c+c*c)/18 - q*q/24 - (c+q/2)**2/18) == 0
F, speed = symbols("F speed")
assert expand(F**8*speed**2+F**6-2*F**7*speed-(F**4*speed-F**3)**2)==0
for V, p in product((1, 8, 125, 1024, 10**6), (Q(1,10**6), Q(2,5), Q(3))):
    P = V*p**2
    assert (V**2*p**3)**2 == V*P**3
print("PASS: cubic/active sign, patch log derivative, Jensen margin,")
print("      zero secant, weighted absorption and volume exponents.")
