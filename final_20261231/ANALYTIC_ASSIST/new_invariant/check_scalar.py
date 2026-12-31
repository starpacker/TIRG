"""Exact operator check using direct commutators, independent of conjugation."""
from sympy import diff, symbols, Matrix, factor, expand, Integer, factorial

q, u, v, t, a, beta, D = symbols("q u v t a beta D", nonzero=True)
z = Matrix([u, v])
X = Matrix([q, u, v])
G = 2*u**2 + 3*v**2
T = u**3 + u*v**2 - 7*v**3
Z = z.dot(z)
theta = 3*t**2 - t + 2
g0 = Matrix([u**3 + 7*v + u*v, v**3 + 5*u*v])
g = g0 - q*Matrix([diff(T, x) for x in z])/18 - z*q**2/6
h = theta + a*G - T/18 + (beta-Z/6)*q - q**3/18
b = Matrix([h, g[0], g[1]])

def grad(f):
    return Matrix([diff(f, x) for x in X])

def generator(f):
    return diff(f, t) + b.dot(grad(f)) + D*sum(diff(f, x, 2) for x in X)

# L_j = ad(P)^j L / (2D)^j acting as u_j . grad + m_j, j >= 1
drift = (b.diff(q)-grad(h)).applyfunc(expand)
mult = -generator(h)/(2*D)
assert drift == Matrix([0, -4*a*u, -6*a*v])
C = {}
for j in range(2, 5):
    mult = diff(mult, q) - drift.dot(grad(h))/(2*D)
    drift = drift.diff(q)
    assert drift.is_zero_matrix
    C[j] = 4*D*mult/factorial(j)
V4 = expand(C[4] + 15*q**2/324)
V3 = expand(C[3] - 4*q*V4 + 20*q**3/324)
assert factor(V4 - (beta/9 - 5*Z/108)) == 0
assert factor(V3 - (theta/9 + a*G/9 - 5*T/81)) == 0
assert expand(Integer(108)/5 * (beta/9 - V4) - Z) == 0

def euler(f):
    return sum(x*diff(f, x) for x in z)

E, EE = euler(V3), euler(euler(V3))
assert expand(9*(6*V3 - 5*E + EE)/6 - theta) == 0
assert expand(9*(3*E - EE)/2 - a*G) == 0
assert expand(-Integer(81)/5*(EE - 2*E)/3 - T) == 0
print("PASS: direct commutators and three homogeneous projections")
