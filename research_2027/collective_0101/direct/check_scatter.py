"""Replay the two Fourier contractions and spherical overlap, not an SDE."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def minus(k, p):
    return tuple(x-y for x, y in zip(k, p))


def norm2(p):
    return sum(x*x for x in p)


def run(r):
    sphere = {p for p in product(range(-r, r+1), repeat=3) if norm2(p)<=r*r}
    v = r**3
    zero = (0, 0, 0)
    overlap = Counter(minus(p, j) for p in sphere for j in sphere)
    assert sum(overlap.values()) == len(sphere)**2
    floor = min(n for p, n in overlap.items() if norm2(p)<=2*r*r)
    assert floor > 0
    for band in (sphere,
                 {p for p in sphere if norm2(p) == r*r},
                 {p for p in sphere if (p[0]+2*p[1]-p[2])%3 == 0},
                 {zero}):
        assert all(minus(zero, p) in band for p in band)
        first = Counter(minus(p,j) for p in band for j in sphere)
        for k in sphere:
            # T=D*K_B*K_U followed by D*K_U*T
            left = sum(first[minus(k, q)] for q in sphere)
            # group both noise frequencies first instead
            right = sum(overlap[minus(k, p)] for p in band)
            assert left == right
            assert 2*left >= len(band)*floor
            assert F(left, v*v) > 0
    print(f"R={r}, {len(sphere)} frequencies x 4 masks, min overlap={floor}")


for radius in range(1, 5):
    run(radius)
