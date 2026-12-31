"""Deterministic rational checks of signed Schur formulas, not a model run."""
from fractions import Fraction as Q
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def plus(x, y, s=1):
    return tuple(a+s*b for a, b in zip(x, y))


def act(a, x):
    return tuple(dot(r, x) for r in a)


def trans(a):
    return tuple(zip(*a))


def solve(a, y):
    t = [list(map(Q, r)) + [Q(b)] for r, b in zip(a, y)]
    for i in range(len(t)):
        t[i] = [v/t[i][i] for v in t[i]]
        for j in range(len(t)):
            if j != i:
                t[j] = list(plus(t[j], t[i], -t[j][i]))
    return tuple(r[-1] for r in t)


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


# Scalar loading kappa=1 and two hidden gradient dimensions. The metric is
# whitened, so (-L) is I-K and the inverse-generator energy is Euclidean.
count = 0
for b, c, d, x, y in product((-1, 0, 2), (0, 1), (-3, 0, 1),
                              (-2, 0, 1), (0, 1, 3)):
    a = ((1, b, c), (-b, 1, d), (-c, -d, 1))
    q = (1, 0, 0)
    r = (0, x, y)
    f = plus(act(a, q), r)
    rr = plus(f, act(trans(a), q), -1)
    xi = solve(a, r)
    psi = solve(a, f)
    t = dot(xi, xi)
    check(xi == plus(psi, q, -1), 'residual solution')
    check(t == dot(r, xi), 'clock')
    check(dot(rr, xi) == dot(psi, psi)-1, 'reverse order')
    check(-xi[0] == b*xi[1]+c*xi[2], 'current sign')
    check((x, y) == act(((1+b*b, b*c+d), (b*c-d, 1+c*c)), xi[1:]),
          'positive Schur correction')
    n = (1, b, c)

    def proj(v):
        return plus(v, n, -Q(dot(v, n), dot(n, n)))

    for field in ((2, 3, -1), (0, 1, 1), (1, 0, 0)):
        pu, pv = proj(r), proj(field)
        theta, m, cross = dot(pu, pu), dot(pv, pv), dot(pu, pv)
        shift = dot(field, xi)
        check(0 <= t <= theta, 'static upper')
        check((2*shift-cross)**2 <= m*theta, 'signed interval')
        check((theta*shift-t*cross)**2 <= t*(theta-t)*(theta*m-cross**2),
              'clock-refined signed interval')
        count += 1
check(Q('.3459')**2/(5*Q('4.81'))>Q('.00497') and
      Q('.3459')**2/(5*144)>Q('.000166'), 'clock thresholds')
print(f'PASS: {count} rational Schur, reversed residual and interval checks.')
