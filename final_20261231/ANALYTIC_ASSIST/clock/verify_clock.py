"""Exact 64-state check of section 7. No physical integrations or sampling."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod
from statistics import NormalDist

VALUES = (2, -1)
WEIGHT = {2: F(1, 3), -1: F(2, 3)}
STATES = tuple(product(VALUES, repeat=6))
INDEX = {x: i for i, x in enumerate(STATES)}
PI = tuple(prod(WEIGHT[j] for j in x) for x in STATES)
SHIFT = tuple(tuple(INDEX[(k,) + x[:-1]] for k in VALUES) for x in STATES)
ONES = (F(1),) * len(STATES)


def mean(f):
    return sum(w * v for w, v in zip(PI, f))


def step(f):
    reset = mean(f)
    return tuple((reset + (f[i] + 2 * f[j]) / 3) / 2 for i, j in SHIFT)


def moments(h):
    u = tuple(x[0] + h * x[1] + F(x[5], 2) for x in STATES)

    @lru_cache(None)
    def backward(powers):
        if not powers:
            return ONES
        head, tail = powers[0], powers[1:]
        return tuple(v ** head * q for v, q in zip(u, step(backward(tail))))

    return lambda powers: mean(backward(powers))


def main():
    assert sum(PI) == 1 and step(ONES) == ONES
    for i in range(len(STATES)):
        f = tuple(F(j == i) for j in range(len(STATES)))
        assert mean(step(f)) == PI[i]
        for _ in range(6):
            f = step(f)
        assert f == (PI[i],) * len(STATES)

    # The four evaluations prove identities of polynomials of degree <= 3.
    for h in map(F, (0, 1, 2, 3)):
        moment = moments(h)
        diff = {1: h - h**2, 4: h**2 / 16 - h / 32, 5: F(1, 64)}
        for lag in range(1, 7):
            powers = (2,) + (0,) * (lag - 1) + (1,)
            assert moment(powers) - moment(powers[::-1]) == diff.get(lag, 0)
            for middle in range(1, lag):
                powers = tuple(int(i in (0, middle, lag)) for i in range(lag + 1))
                expected = h / 32 if (lag, middle) == (5, 1) else F(0)
                assert moment(powers) == expected
        if h == 0:
            count = 0
            for powers in product(range(5), repeat=5):
                if sum(powers) <= 4:
                    assert moment(powers) == prod(moment((p,)) for p in powers)
                    count += 1
            assert count == 126

    # h-dependent lag contrast polynomials have been verified above.
    a5 = 4 * F(1)**2 + F(1, 32)**2
    ainf = F(1, 64)**2
    assert a5 == F(4097, 1024) and ainf == F(1, 4096)
    print("stationary reset-shift chain: 64 states, P^6 = Pi")
    print("all cubic lag polynomials verified, span 1..6")
    print("h=0 five-frame moments of total degree <= 4 factorize:", count)
    print("I5/h^8 limit:", a5 / 2)
    print("KL rate per frame / h^6 limit:", ainf / 2)
    print("error 0.2 constant (rounded): %.10f" % (4 * NormalDist().inv_cdf(.8)**2))


if __name__ == "__main__":
    main()
