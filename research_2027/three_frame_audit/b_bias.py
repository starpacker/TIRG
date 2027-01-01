"""B ring, N >= 9. Certified squared conditional clipping bias at cap 2.

Run beside clip2.py and finite_lag.py. All computations, including the
outward-rounded output, use exact fractions and integers.
"""

from fractions import Fraction as F
from math import factorial

from clip2 import exp_negative_upper, lower, sqrt_upper, upper
from finite_lag import check, onsite, up


M, KAPPA, U = F("0.8"), F("0.45"), F("0.4")
A = M + 2 * KAPPA
SIGMA, CAP = F("0.4"), F(2)
PHI0_UP = F("0.399")
N_MIN = 9
DX = F(1, 200)


def excess_upper(x):
    """Upper bound on E[(x + Gaussian noise - 2)_+]."""
    z = abs(x - CAP) / SIGMA
    # Taylor to even order in the argument of exp(-v), including its integral.
    total = sum(
        (-z*z/2)**k * (1 + z*z/(2*k+1)) / factorial(k)
        for k in range(49)
    )
    bound = max(x - CAP, F(0)) + SIGMA * (PHI0_UP * total - z/2)
    check(bound >= 0, "excess sign")
    return up(bound, 14)


def beta_lower(alpha, r):
    # Supersolution w_j = r^j + r^(N-j) on the path left by pinning site 0.
    check(0 < r < 1 and KAPPA * (r + 1/r) <= alpha, "path comparison")
    return A - 2 * KAPPA * (r + r**(N_MIN - 1))


def integrated_bias(beta, normalizer, cells, keep_quartic):
    """Use a decreasing density envelope on the left and the excess on the right."""
    check(beta/2 + 4*U >= 2, "tail exponent")
    factor = normalizer * PHI0_UP
    check(factor**2 <= beta, "tail prefactor")
    integral = F(0)
    for x, excess in cells:
        precision = beta + U*x*x
        density = factor * sqrt_upper(1/precision, 14)
        density *= exp_negative_upper(beta*x*x/2 + U*x**4/4)
        if keep_quartic:
            # Gaussian expectation of 1 - u*y^4/4 + (u*y^4/4)^2/2.
            density *= 1 - 3*U/(4*precision**2) + 105*U**2/(32*precision**4)
        check(density >= 0, "density sign")
        integral += DX * up(density * excess**2, 14)

    # For x >= 4, x^2 times exp(-2*x^2) integrates to at most (65/64)*exp(-32).
    tail = F(65, 64) * exp_negative_upper(F(32))
    return 2 * (integral + tail)


def main():
    check(2*F("3.141")*PHI0_UP**2 > 1, "normal density constant")
    lo, hi = onsite(A, U)
    check(0 < lo <= hi and A + 2*U*hi < F("2.045"), "radial normalization")
    count = int(4/DX)
    check(count * DX == 4, "grid")
    cells = [(i*DX, excess_upper((i+1)*DX)) for i in range(count)]

    beta0 = beta_lower(A, F("0.287"))
    baseline = integrated_bias(beta0, F("2.045"), cells, False)
    check(baseline <= F("0.0002"), "quadratic envelope")

    alpha = 1/hi
    beta = beta_lower(alpha, F("0.202"))
    normalizer = (A + 2*U*hi) / (1 + 2*KAPPA**2*lo**2)
    refined = integrated_bias(beta, normalizer, cells, True)
    check(refined <= F("0.000147"), "refined envelope")

    print("B ring N>=9  m=0.8 kappa=0.45 u=0.4  noise_sd=0.4 clip=2")
    print("cells", count, "width", DX, "domain [0,4]")
    print("I1/I0 in", lower(lo, 12), upper(hi, 12), "I0_inverse_le", upper(A+2*U*hi, 12))
    print("baseline beta_ge", lower(beta0, 12), "R_le", upper(baseline, 12))
    print("refined alpha_ge", lower(alpha, 12), "beta_ge", lower(beta, 12))
    print("refined normalizer_le", upper(normalizer, 12), "R_le", upper(refined, 12))
    print("PASS  R <= 0.000147")


if __name__ == "__main__":
    main()
