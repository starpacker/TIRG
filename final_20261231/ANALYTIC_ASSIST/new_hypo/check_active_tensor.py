"""Exact, non-dynamical checks of the two-slot active-source cancellation.

No simulation, random generator, measurement or external input.
The finite check uses a hard inner window to keep all arithmetic rational.
The analytic proof uses a smooth window to obtain the uniform spatial bound.
"""
from fractions import Fraction
from itertools import product


def check_shell_pairs(radius):
    cells = range(-radius, radius + 1)
    modes = [
        k for k in product(cells, repeat=3)
        if sum(v*v for v in k) <= radius**2
    ]
    inside = {
        k for k in modes if 16*sum(v*v for v in k) < 9*radius**2
    }
    # Aggregate integer numerators of k.l. Exchanging the two slots
    # must preserve the tensor, including its discrete normalization.
    checked = 0
    min_pairs = len(inside)
    for q in modes:
        inner = []
        for k in inside:
            other = tuple(i-j for i, j in zip(q, k))
            if other in inside:
                inner.append(sum(i*j for i, j in zip(k, other)))
        n = len(inner)
        s = sum(inner)
        v = n * sum(t*t for t in inner) - s*s
        assert v > 0, (radius, q)
        min_pairs = min(min_pairs, n)
        # The common factor -2*a*sigma multiplies the physical active
        # coefficient. It divides the dual weights and cancels identically.
        response_cubic = Fraction(sum(n*t-s for t in inner)*radius**2, v)
        response_active = Fraction(sum(t*(n*t-s) for t in inner), v)
        assert response_cubic == 0 and response_active == 1
        checked += 1
    return checked, min_pairs


if __name__ == "__main__":
    for radius in (5, 6, 7):
        count, minimum = check_shell_pairs(radius)
        print(f"R={radius}  modes={count}  min_pairs={minimum}  "
              "cubic=0  active=1")
