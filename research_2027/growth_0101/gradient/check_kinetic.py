"""Exact checks for product derivatives, drift pairing and exponents."""

from fractions import Fraction as Q

from sympy import I, Rational as R, conjugate, diff, expand, simplify, symbols

x, y, r = symbols("x y r", real=True)
z, a, d = symbols("z a d")
a0, a1, b0, b1 = symbols("a0 a1 b0 b1")
# A disk zero factor has boundary modulus 1 and a controlled logarithmic derivative.
for alpha in (R(1, 4), -R(1, 2)+I/3, I*R(3, 7)):
    h = r*(z-alpha)/(r**2-conjugate(alpha)*z)
    expr = expand((r*(x+I*y-alpha))*conjugate(r*(x+I*y-alpha))
                  -(r**2-conjugate(alpha)*(x+I*y))*(r**2-alpha*(x-I*y)))
    assert simplify(expr.subs(y**2, r**2-x**2)) == 0
    assert simplify((diff(h, z)/h).subs(z, 0)+1/alpha-conjugate(alpha)/r**2) == 0
# Exact convex remainder.
assert expand((x+d)**4-x**4-4*x**3*d-d**4/3 - 6*d**2*(x+d/3)**2) == 0
# With B_i = a_i + b_i, the difference is a stationary endpoint increment.
raw = a0*(b1-b0) + ((a1+b1)-(a0+b0))*b1
assert expand(raw-(b1-b0)**2/2 - (a1*b1-a0*b0+(b1**2-b0**2)/2)) == 0
# Large shell bound when every term is at least two.
for n in range(1, 100):
    assert 2*n <= 2**n
alpha = Q(1, 3)
p_power = 1/(2-alpha)
log_power = Q(2, 3)*p_power
assert (p_power, log_power) == (Q(3, 5), Q(2, 5))
assert 1-p_power == Q(2, 5)
assert (1+p_power)/2 == Q(4, 5)
assert 1-(1+p_power)/2 == Q(1, 5)
print("PASS: disk factors, thermal remainder, drift sign and all exponents")
