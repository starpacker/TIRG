"""Exact algebra checks for the spatial estimate. No M1 sampling."""

from fractions import Fraction

from sympy import Function, Matrix, Rational, diff, expand, eye, hessian, symbols, trace

# Frequency support and the powers in the Campanato-type induction.
r, p, delta, t = symbols("r p delta t", positive=True)
assert expand(1 - 1/r + 1/(2*r) - (1 - 1/(2*r))) == 0
assert (Rational(1, 4)+p/2)*4/3 == Rational(1, 3)+2*p/3
assert expand((Rational(1, 3)+2*p/3).subs(p, Rational(1, 4)-delta)
              - (Rational(1, 2)-2*delta/3)) == 0
for C1 in (1, 5, 37):
    theta = Fraction(2*C1-1, 2*C1)
    for lam in (Fraction(1, 25), Fraction(1, 97)):
        # Model bound mu = lambda**nu with lambda < mu < 1 and mu > theta.
        mu = (theta+1)/2
        assert lam < mu
        bound = max(Fraction(1), 1/(mu-theta))
        energy = Fraction(1)
        for j in range(100):
            assert energy <= bound*mu**j
            energy = theta*energy + lam**j

# Three-dimensional K(X^2 v) product rule.
coords = symbols("r1:4")
X = Function("X")(*coords)
v = Function("v")(*coords)


def K(f):
    return -sum(diff(f, a, 2) for a in coords)


def grad(f, axes):
    return Matrix([diff(f, a) for a in axes])


q = grad(X, coords)
assert expand(K(X**2*v) - (X**2*K(v) + 2*X*v*K(X)
                            - 2*v*q.dot(q) - 4*X*q.dot(grad(v, coords)))) == 0

# Exact generator identities with nonsymmetric nonlinear drift.
x, y, z, D, s, beta = symbols("x y z D s beta")
axes = (x, y, z)
b = Matrix([beta*x - x**3 + y*z + y**2, -y - x*z**2, z + x*y])
J = b.jacobian(axes)
f = x**2*y + y**3 + z**2 - 2*y*z
g = grad(f, axes)
H = hessian(f, axes)


def lap(f):
    return sum(diff(f, a, 2) for a in axes)


def generator(f):
    return grad(f, axes).dot(b) + D*lap(f)


Lf = generator(f)
LLf = generator(Lf)
check = (b.dot(H*b) + g.dot(J*b) + 2*D*b.dot(g.applyfunc(lap))
         + D*g.dot(b.applyfunc(lap)) + 2*D*trace(H*J))
assert expand(LLf-check) == 0
assert expand(generator(f*Lf)-Lf**2-f*LLf-2*D*g.dot(grad(Lf, axes))) == 0
assert (grad(Lf, axes)-H*b-J.T*g-D*g.applyfunc(lap)).applyfunc(expand).is_zero_matrix

G = eye(3)
G[1, 1] = Rational(97, 100)
G[2, 2] = Rational(22, 25)
u = G.inv()*b
W = 1+u.dot(b)
assert expand(generator(W)-2*u.dot(J*b+D*b.applyfunc(lap))
              -2*D*trace(J.T*G.inv()*J)) == 0
print("PASS: bandwidth, 600 recursion steps, product rule, generator and metric identities")
