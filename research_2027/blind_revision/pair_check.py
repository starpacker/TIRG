"""Exact comparison for archived binary triples. Standard library only."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json

BITS = tuple(product(range(2), repeat=3))
PAIRS = ((0, 1), (1, 2), (0, 2))


def margins(z):
    ans = []
    for i, j in PAIRS:
        m = [F(0)] * 4
        for xyz, x in zip(BITS, z):
            m[2 * xyz[i] + xyz[j]] += x
        ans.append(tuple(m))
    return tuple(ans)


def equilibrium(q):
    """Positive CT reversible model P matching all three pair margins of q."""
    assert len(q) == 8 and sum(q) == 1 and min(q) >= 0
    left, right, far = margins(q)
    p = left[1] + left[3]
    assert 0 < p < 1 and left == right
    for m in (left, far):
        assert m[1] == m[2] and m[1] + m[3] == p
    r, s = [1 - m[1] / (p * (1 - p)) for m in (left, far)]
    assert 0 < r < 1 and r * r <= s < r
    a = (r - s) / (1 - r)
    b = (s - r * r) / (1 - 2 * r + s)
    assert 0 < a < 1 and 0 <= b < 1
    pi = (1 - p, p)

    def t(i, j):
        return a * (i == j) + (1 - a) * pi[j]

    P = tuple(pi[i] * (b * (i == j == k) + (1 - b) * t(i, j) * t(j, k))
              for i, j, k in BITS)
    assert min(P) > 0 and sum(P) == 1 and margins(P) == margins(q)
    return P


def bounds(w, q):
    """Return per-word upper bounds, before multiplication by n or n/k."""
    assert len(w) == 8 and min(w) >= 0 and sum(w) == 1
    P = equilibrium(q)
    R = tuple(p + x - z for p, x, z in zip(P, w, q))
    assert min(R) > 0 and sum(R) == 1 and margins(R) == margins(w)
    chi = sum((x - z)**2 / p for x, z, p in zip(w, q, P))
    quad = sum((x - z)**2 / (2 * min(p, u)) for x, z, p, u in zip(w, q, P, R))
    return min(chi, quad), chi, min(R)


def log_interval(x, m=100):
    """atanh series with signed tail bounded in absolute value."""
    assert x > 0
    z = (x - 1) / (x + 1)
    p = z
    s = F(0)
    for j in range(m):
        s += 2 * p / (2 * j + 1)
        p *= z * z
    err = 2 * abs(p) / ((2 * m + 1) * (1 - z * z))
    return s - err, s + err


def above(x):
    """Strict upper decimal at 8 places, using integers only."""
    scaled = x * 10**8
    m = 1 + scaled.numerator // scaled.denominator
    assert x < F(m, 10**8)
    return f'{m // 10**8}.{m % 10**8:08d}'


def main():
    path = Path(__file__).resolve().parents[1] / 'experimental_test/out/all_windows.json'
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == 'efb9e5deb7567069c29cecace76f1afdb475dea6bf4d04109f71038165ab1a22'
    print('all_windows.json SHA-256', digest)
    print('start  k  n  T_strict_lower  chi_n/k_upper  U_n/k_upper  U_n_upper')
    logs = [log_interval(x) for x in (F(3, 5), F(8, 5), F(1, 10))]
    rows = json.loads(raw)
    assert [row['start'] for row in rows] == [250, 260, 270, 290, 300, 310, 330]
    for row in rows:
        k, words = row['k'], row['words']
        n = sum(words)
        assert n + 2 * k == 100000
        w = tuple(F(x, n) for x in words)
        q = tuple(F(x) / n for x in row['stationary'])
        u, chi, min_r = bounds(w, q)
        counts = words[7], words[3] + words[6], words[2]
        low, high = [sum(count * ab[i] for count, ab in zip(counts, logs)) / k
                     for i in (0, 1)]
        floor = (low * 10000).numerator // (low * 10000).denominator
        assert F(floor, 10000) < low <= high < F(floor + 1, 10000)
        assert min_r > F(32, 1000)
        assert low > 48 and chi * n / k < F(63, 10000)
        assert u * n / k < F(33, 10000) and u * n < F(21, 100)
        print(row['start'], k, n, f'{floor // 10000}.{floor % 10000:04d}',
              above(chi * n / k), above(u * n / k), above(u * n))
    print('PASS: rational inequalities, all three ordered pair margins, T log intervals')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    main()
