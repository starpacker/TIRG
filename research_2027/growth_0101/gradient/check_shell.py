"""Finite shell counts and exact cross-generator and exponent checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product

from sympy import Matrix, diff, expand, hessian, symbols


def count_pairs(radius):
    # A small cap inside ||j|-R| <= 1. Full proof uses covering by cones.
    cap = [(x, y, z) for x, y, z in product(range(-radius-1, radius+2), repeat=3)
           if (radius-1)**2 <= x*x+y*y+z*z <= (radius+1)**2
           and 3*z >= radius]
    counts = Counter((x+u, y+v, z+w) for x, y, z in cap for u, v, w in cap)
    assert all(3*z >= 2*radius for x, y, z in counts)
    # Unit cube enlargement puts each point inside the intersection of
    # two annuli ||j|-R|<=2. Height <= 12, cross-section area <=8*pi*R.
    assert max(counts.values()) <= 384*radius


for R in (4, 7, 9):
    count_pairs(R)

x, y, D = symbols("x y D")
axes = (x, y)
b = Matrix((x-y**2, x**2 - y**3))
J = b.jacobian(axes)
f = x**2*y + y**3
g = x**3*y**2 + y**4


def grad(h):
    return Matrix([diff(h, t) for t in axes])


def lap(h):
    return sum(diff(h, t, 2) for t in axes)


def generator(h):
    return grad(h).dot(b)+D*lap(h)


v, H = grad(g), hessian(g, axes)
Lg = generator(g)
LLg = generator(Lg)
test = (b.dot(H*b)+v.dot(J*b)+2*D*v.applyfunc(lap).dot(b)
        + D*v.dot(b.applyfunc(lap))+2*D*(H*J).trace()+D**2*lap(lap(g)))
assert expand(LLg-test) == 0
assert expand(generator(f*Lg)-generator(f)*Lg-f*LLg-2*D*grad(f).dot(grad(Lg))) == 0
a = (Q(1, 2)-Q(1, 12))/3
assert a == Q(5, 36)
z = (Q(1, 2)-a)*Q(6, 5)
p = Q(1, 2)*Q(6, 5)
assert (z, p) == (Q(13, 30), Q(3, 5))
assert (z/2, (1+p)/2) == (Q(13, 60), Q(4, 5))
assert (Q(1, 2)-z)/(p-Q(1, 2)) == Q(2, 3)
print("PASS: 3 cap counts, asymmetric product test, full generator, exact exponents")
