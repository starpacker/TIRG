"""Exact coefficient check of unscaled and rescaled multi-coordinate deletion."""
from fractions import Fraction as F
from math import prod


def fall(m, l):
    return prod(m-r for r in range(l))


def extrapolate(nodes, target, values):
    return sum(x * prod(F(target-b, a-b) for b in nodes if a != b)
               for a, x in zip(nodes, values))


N = 0
for n in list(range(4, 45)) + [128, 1025, 10**6 + 3]:
    for d in range(4):
        for l in (range(1, d+1) if d else [0]):
            plain = [F(fall(m, l), fall(n-1, l)) for m in range(4)]
            assert extrapolate(range(4), n-1, plain) == 1
            for alpha in [F(1,100), F(1,5), F(1,2), F(99,100)]:
                k = max(1, alpha*(n-1)//3)
                assert 3*k < n and F(n-3*k,n) >= min(F(1,4), 1-alpha)
                nodes = [F(n-1, j*k) for j in (1, 2, 3)]
                vals = [t**d * F(fall(j*k, l), fall(n-1, l))
                        for j, t in enumerate(nodes, 1)]
                assert extrapolate(nodes, 1, vals) == 1
                assert max(nodes) <= 6 / alpha
                N += 1
print("PASS: exact interpolation and deletion probabilities for", N, "cases")

# Twice cos(x) times cos(x)-cos(3x)+cos(5x) kills both anisotropic harmonics.
harmonics = [0] * 7
for j, sign in [(1, 1), (3, -1), (5, 1)]:
    harmonics[j-1] += sign
    harmonics[j+1] += sign
assert harmonics == [1, 0, 0, 0, 0, 0, 1]
print("PASS: signed cross statistic cancels second and fourth angular harmonics")

# First shell projections of all cubic monomials built only from retained IR entries.
from itertools import combinations_with_replacement
zero = (0, 0, 0)
basis = [{zero: 1}]
for axis in range(3):
    e = tuple(int(axis == j) for j in range(3))
    f = tuple(-x for x in e)
    basis += [{e: 1, f: 1}, {e: 1, f: -1}]  # sin multiplied by a nonzero scalar


def multiply(a, b):
    out = {}
    for p, x in a.items():
        for q, y in b.items():
            k = tuple(s+t for s, t in zip(p, q))
            out[k] = out.get(k, 0) + x*y
    return out


tested = 0
for i, target in enumerate(basis):
    for a, b, c in combinations_with_replacement(basis[:i]+basis[i+1:], 3):
        assert multiply(multiply(a, b), multiply(target, c)).get(zero, 0) == 0
        tested += 1
print("PASS: all", tested, "first-shell cubic projections vanish")
