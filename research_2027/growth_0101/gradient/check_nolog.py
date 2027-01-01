"""Check constants, thermal algebra and exponents, without M1 sampling."""

from fractions import Fraction as Q

from sympy import Matrix, expand, symbols


radius = Q(1, 3)
poisson_min = (1-radius)/(1+radius)
assert poisson_min == Q(1, 2)
assert 1/radius**2 == 9
# c = 1/4 works for the stronger quartic remainder.
w, u, n = symbols("w u n")
assert Matrix([[6, 2], [2, 1]])*Matrix([w, u]) == Matrix([6*w+2*u, 2*w+u])
assert expand((w+u)**4 - w**4 - 4*w**3*u - (6*w**2+4*w*u+u**2)*u**2) == 0
assert (6-Q(1, 4))*(1-Q(1, 4)) > 4
assert expand(((w+n)**2+n**2-w**2/2)*2-(w+2*n)**2) == 0
# Scalar identity behind integration by parts with K = -d^2/dx^2.
x, f, z, dx, df, dz, ddz = symbols("x f z dx df dz ddz")
total = dx*f*dz + x*df*dz + x*f*ddz
assert expand(f*dx*dz - (x*f*(-ddz)-x*df*dz) - total) == 0
# The stationary endpoint increment has zero expectation.
a0, a1, b0, b1 = symbols("a0 a1 b0 b1")
raw = a0*(b1-b0) + ((a1+b1)-(a0+b0))*b1
assert expand(raw-(b1-b0)**2/2 - (a1*b1-a0*b0+(b1**2-b0**2)/2)) == 0
alpha = Q(1, 2)/(1+Q(1, 2))
p = 1/(2-alpha)
assert (alpha, 2*p, 1-p) == (Q(1, 3), Q(6, 5), Q(2, 5))
assert ((1+p)/2, 1-(1+p)/2) == (Q(4, 5), Q(1, 5))
print("PASS: Poisson bound, weighted quartic, active pairing, stationary terms and powers")
