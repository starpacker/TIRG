"""D-B02 round 2. Algebra audits only, no data or trajectory simulation.
Run with Python 3 and SymPy as "python verify2.py".
"""

from fractions import Fraction as Fr
from itertools import accumulate
from sympy import Matrix, Rational as Q, diff, expand, symbols


def assert_zero(*vals):
    for val in vals:
        assert expand(val) == 0, val


# Scalar pointwise expansion before applying any Galerkin projection.
z, d, dz, dd, g, c, a, l, r = symbols("z d dz dd g c a l r")
b = lambda x, dx: l*x - c*x**3 + g*dx**2
db = lambda x, dx: l*d - 3*c*x*x*d + 2*g*dx*dd
jump = b(z+d, dz+dd) - b(z, dz)
C = lambda x: -3*c*x*d*d + g*dd*dd
assert_zero(db(z+d, dz+dd)-jump-C(z+d)-c*d**3,
            jump-db(z, dz)-C(z)+c*d**3)
# (1-a) scaling and retained coercivity.
assert_zero((1-a)*db(z, dz)-db((1-a)*z, (1-a)*dz)
            + a*l*d + 3*c*a*(1-a)*z*z*d)
assert_zero((z*z+z*d+d*d/3) - ((z+d)**2+z*z)/6 - (2*z+d)**2/6)
print("PASS  pointwise active/cubic endpoint signs, retained coercivity")

# Exact linear algebra fixture. First coordinate observed, last two hidden.
# E evaluates fields, G evaluates a derivative. No dynamics are sampled.
E = Matrix([[1,2,-1],[1,1,2],[1,-2,1],[1,-1,-2]])
G = Matrix([[0,-1,2],[0,1,3],[0,-2,1],[0,2,-3]])
K = Matrix.diag(-1,-3,-4)
J = 4
h, q, c, g = Q(1,7), Q(1,9), Q(1,18), -Q(2,7)
low = [Q(2*i-3,11) for i in range(J+1)]
weights = [Q(9,8)**(j-J) for j in range(J+1)]
y = [Matrix([low[i], Q(5-i,7), Q(2*i+3,9)]) for i in range(J+1)]
z = [Matrix([low[i], Q(i-2,3), -Q(i+2,5)]) for i in range(J+1)]
d = [v-u for v,u in zip(y,z)]


def point_pow(v, p):
    return v.applyfunc(lambda t: t**p)


def force(v):
    return K*v + E.T*(-c*point_pow(E*v,3) + g*point_pow(G*v,2))


def nonlinear(v, u, sign):
    return E.T*(-3*c*(E*v).multiply_elementwise(point_pow(E*u,2))
                + g*point_pow(G*u,2) + sign*c*point_pow(E*u,3))


def noise(v, j):
    return v[j+1]-v[j]-h*force(v[j])


t = symbols("t")


def directional_score(v, first, last):
    pert = [x+t*weights[j]*d[j] if first <= j <= last else x
            for j,x in enumerate(v)]
    score = 0
    for j in range(J):
        res = noise(pert, j)
        score += diff(res.dot(res)/(2*q*h), t).subs(t,0)
    return q*score


rhs = 0
for j in range(J):
    D0 = (d[j+1]-d[j])/h - (force(y[j])-force(z[j]))
    assert D0[0] != 0  # Low feedback must be included in the full square.
    rhs += h*weights[j]*D0.dot(D0)
    rhs += (weights[j+1]-weights[j])*D0.dot(d[j+1])
    rhs -= weights[j]*noise(y,j).dot(nonlinear(y[j], d[j], +1))
    rhs -= weights[j]*noise(z,j).dot(nonlinear(z[j], d[j], -1))

full = directional_score(y,0,J)-directional_score(z,0,J)
start = directional_score(y,0,0)-directional_score(z,0,0)
interior = directional_score(y,1,J)-directional_score(z,1,J)
assert full == rhs and start != 0 and interior == rhs-start
print("PASS  full weighted action derivative (16), observed coordinate and initial correction")

for degree in (2,3):
    scalars = [Q((-1)**j*(j+2), j+3) for j in range(J)]
    sums = list(accumulate(scalars))
    u = [weights[j]*(j+1)**degree for j in range(J)]
    assert sum(x*v for x,v in zip(scalars,u)) == (
        sums[-1]*u[-1] - sum(sums[i]*(u[i+1]-u[i]) for i in range(J-1)))
print("PASS  discrete prefix summation by parts, degrees 2 and 3")

# Exponents in R. Check all prescribed margins separately.
eps, ell, Kmesh = Fr(1,100), -Fr(1,4), 64
matrix = (-3 + 2 + Fr(1,2) + 2*eps)/2 + eps
assert matrix == -Fr(1,4) + 2*eps
entropy = -Fr(3,2) + Fr(1,2) + 1
assert entropy == 0
trilinear = entropy + eps - Fr(1,2) + eps
variation = max(-ell, Fr(1,4) + eps)
err = ell/2 + max(matrix,trilinear) + variation
assert err == -Fr(1,8)+3*eps < 0
assert 13 - Kmesh/2 < 0 and 10-Kmesh < 0
assert 70-100 <= -30
print("PASS  exponent margins, secant noise relative to energy =", err)

# Finite conditional distributions, positive-power tilt and its two marginals.
for r in (3,5,7):
    vals = [-3,1,8]
    mass = [Fr(1,5), Fr(1,2), Fr(3,10)]
    avg = lambda a: sum(p*v for p,v in zip(mass,a))
    mean = avg(vals)
    positive = [max(0,v-mean) for v in vals]
    sigma = Fr(1,4)
    f = [1+(v/sigma)**r for v in positive]
    assert (avg([v*weight for v,weight in zip(vals,f)])-avg(f)*mean
            == avg([v**(r+1) for v in positive])/sigma**r)
print("PASS  tilted vs ordinary marginal difference, positive moments")
# Linear tilt of the same conditional marginal in section 9.
theta = Fr(1,100)
tilt = [1+theta*(v-mean) for v in vals]
assert avg(tilt) == 1 and min(tilt) > 0
assert avg([v*f for v,f in zip(vals,tilt)])-mean == (
    theta*avg([(v-mean)**2 for v in vals]))
k, x, y = symbols("k x y")
assert_zero(2*k*(2*k*x*x+y*y/(2*k)-2*x*y)-(2*k*x-y)**2)
assert 13-Kmesh/2 == -19
print("PASS  linear tilt, sharp endpoint coefficient, stopped log-likelihood bracket")
print("Scope: exact algebra only. No trajectory, asymptotic, mass-window or Gate D validation.")
