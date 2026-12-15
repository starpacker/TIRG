"""Check the two-leg input blocks of link.npz by explicit momentum sums.

No sparse generator or orbit tables are imported. This checks all entries of
two 9-by-9 submatrices, not the full Gram matrix or the infinite tail.
"""
from itertools import product
from pathlib import Path

import numpy as np


rho = 2.670105867352688
xyz = np.array([p for p in product(range(-3, 4), repeat=3)
                if sum(x*x for x in p) <= 9])
k = 9 * (xyz*xyz).sum(1)
q = k + rho
ids = np.flatnonzero(k > 0)
# The vacuum is row zero. Pair orbits follow in first-occurrence order.
# Separate the two signed-permutation orbits with squared length nine.
orbits = {}
for i in ids:
    orbits.setdefault(tuple(sorted(abs(xyz[i]))), []).append(i)
reps = np.array([v[0] for v in orbits.values()])
num = np.array([len(v) for v in orbits.values()])
assert len(reps) == 9 and num.sum() == 122
qs = q[reps]
lut = np.full((7, 7, 7), -1, dtype=int)
lut[tuple((xyz[ids] + 3).T)] = ids


def gram(legs, x):
    # Exchange of both input legs requires a zero-sum complement.
    # A single nonzero leg cannot supply it. Two legs give a pair (k,-k).
    out = np.zeros((9, 9))
    if legs == 4:
        pair = (qs[:, None] + q[ids]) / np.outer(qs, q[ids]) / np.sqrt(24)
        rate = 2 * (qs[:, None, None] + qs[None, :, None] + q[ids])
        out += 6 * np.sqrt(np.outer(num, num)) * (
            (pair[:, None, :] * pair[None, :, :]) / rate).sum(2)
    # No exchange and one exchange are diagonal in the pair orbit.
    # For one exchange the orbit average equals the representative value.
    rest = np.array(list(product(ids, repeat=legs - 2)))
    momentum = xyz[rest].sum(1)
    for i in ids:
        tail = -xyz[i] - momentum
        ok = (abs(tail) <= 3).all(1)
        j = lut[tuple((tail[ok] + 3).T)]
        tuples = np.c_[np.full(len(j), i), rest[ok], j][j >= 0]
        Q = q[tuples]
        t = Q.sum(1)
        if legs == 4:
            a = -t / 48
        else:
            # Use the physical dot product at the drive vertex.
            a = -x * (t + rho) / 12
            for h in range(3):
                u = xyz[tuples[:, (h+1) % 3]]
                v = xyz[tuples[:, (h+2) % 3]]
                a -= 0.01 * Q[:, h] * 9 * (u*v).sum(1) / 3
        amp2 = a*a * (24 if legs == 4 else 6) / Q.prod(1)
        inc = amp2 / (2*qs[:, None] + t)
        out[np.diag_indices(9)] += inc.sum(1) * (1 + 2*legs*(reps == i))
    return out


if __name__ == '__main__':
    with np.load(Path(__file__).with_name('link.npz')) as data:
        for legs in (4, 3):
            poly = data[str(legs + 2)][:, 1:10, 1:10]
            for x in (0., 2.5, -2.):
                stored = (poly * (x**np.arange(5))[:, None, None]).sum(0)
                direct = gram(legs, x)
                print('pair to degree, x, max absolute difference',
                      legs + 2, x, np.max(abs(stored - direct)), flush=True)
                np.testing.assert_allclose(stored, direct, rtol=0, atol=1e-11)
