"""Algebra checks for the positive-negative time pairing."""

from sympy import Rational as R, symbols, expand, diff, limit, simplify, pi, integrate

x, m, a, beta, w0, w1, y, d, f = symbols("x m a beta w0 w1 y d f")
def b(u):
    return f+beta*u-(u**3+3*u*a)/18

lam = a/6-beta+(x*x+x*m+m*m)/18
ell = (x**2+4*a)/24-beta
assert expand(b(x)-b(m)+(x-m)*lam) == 0
assert expand(lam-ell-(x+2*m)**2/72) == 0
assert expand(w1*d*d-y*y*(w0-w1)+2*w1*y*d-(w1*(y+d)**2-w0*y*y)) == 0
z, eps, om = symbols("z eps om", positive=True)
# Integral of exp(-eps |u|) cos(u z) on the real line. Differentiate to insert |u|.
cos_transform = 2*eps/(eps**2+z**2)
moment = -diff(cos_transform, eps)
assert simplify(moment-2*(eps**2-z**2)/(eps**2+z**2)**2) == 0
assert limit(-moment/(2*pi), eps, 0, dir="+") == 1/(pi*z**2)
for lo, hi in [(R(1, 10), R(1, 9)), (1, 2), (27, 31)]:
    assert simplify(2*integrate(1/(pi*z**2), (z, lo, hi)) -
                    2/pi*(1/R(lo)-1/R(hi))) == 0
print("PASS: secant, stationary weighted differences, Fourier signs, three bands")
