"""Rational certificates for the original clip-2 diagnostic of the stationary M2 field.

Run this file beside finite_lag.py. No simulations, data files or third-party
packages are required. All bounds and printed decimal digits use integers
and exact fractions.
"""

from fractions import Fraction as F
from math import factorial, isqrt

import finite_lag as lag


H = F(3, 4)
T = 2 * H
NOISE_SD = F(2, 5)
CAP = F(2)
DENSITY_C2 = F("52.8")


def decimal(x, digits):
    """Format a fraction already rounded outward on the requested grid."""
    units = x * 10**digits
    lag.check(units.denominator == 1, "nonintegral digit count")
    whole, tail = divmod(abs(units.numerator), 10**digits)
    sign = "-" if x < 0 else ""
    return f"{sign}{whole}.{tail:0{digits}d}"


def upper(x, digits=9):
    return decimal(lag.up(x, digits), digits)


def lower(x, digits=9):
    return decimal(lag.down(x, digits), digits)


def sqrt_upper(x, digits=12):
    """The smallest multiple of 10**(-digits) at least sqrt(x)."""
    lag.check(x >= 0, "square root")
    scale = 10**digits
    n = isqrt((x.numerator * scale**2) // x.denominator)
    result = F(n, scale)
    return result if result**2 == x else F(n + 1, scale)


def exp_negative_upper(x):
    """Use the reciprocal of a positive partial sum for exp(x)."""
    lag.check(x >= 0, "negative exponential argument")
    return 1 / sum(x**k / factorial(k) for k in range(27))


def excess_upper(x):
    """Upper bound for E[(x + noise - 2)_+] on [0, 4]."""
    lag.check(0 <= x <= 4, "excess interval")
    z = abs(x - CAP) / NOISE_SD
    # Even Taylor order for exp(-z^2/2) and its integral from 0 to z.
    w = sum(
        (-z * z / 2)**k * (1 + z * z / (2 * k + 1)) / factorial(k)
        for k in range(49)
    )
    # 1/sqrt(2*pi) < 2/5.
    result = max(x - CAP, F(0)) + NOISE_SD * (F(2, 5) * w - z / 2)
    lag.check(result >= 0, "negative excess")
    return result


def squared_bias_upper(m, c, u):
    """Bound E[(x - E[clip(x + noise) | x])^2] uniformly in volume."""
    a = m + c
    beta = a - c * c / (2 * m)
    lag.check(a + 2 * u / a < 2, "radial normalization")
    lag.check(beta >= F("1.53"), "effective quadratic coefficient")
    lag.check(4 <= F(13, 20)**2 * F(25, 4) * beta, "density prefactor")
    lag.check(beta / 2 + 4 * u >= 1, "Gaussian tail above 4")

    # Integrate on [0,4] with left endpoints for the density envelope
    # and right endpoints for the increasing excess. Round each cell up.
    dx = F(1, 50)
    integral = F(33, 16) * exp_negative_upper(F(16))
    for j in range(200):
        x = j * dx
        weight = exp_negative_upper(beta * x**2 / 2 + u * x**4 / 4)
        integral += dx * lag.up(weight * excess_upper(x + dx)**2, 10)
    return 2 * F(13, 20) * integral


def transport_upper(m, c, u, D, b):
    """Check the finite-lag input coupling with the smaller clip amplitude."""
    c0 = F("0.003")
    lag.check(D**2 + b**2 <= (2 * D + c0 / (2 * u))**2, "quartic growth")
    lag.check(c0 <= D * u / 2, "difference dissipation")
    lag.check((m + c)**2 * D**2 >= (D**2 + b**2) * c**2, "linear loss")
    lag.check(m >= 1 and 4 * T * c0 < m, "input and moment bounds")
    moment = 1 / (1 - 4 * T * c0 / m)
    value = 2 * CAP**2 * (2 * (1 + moment) + 2 * D * T * moment + 2 * NOISE_SD**2)
    lag.check(value <= DENSITY_C2, "transport coefficient")
    return value


def certify(name, m, ring_kappa, u, D, b, delta):
    # The original ring has degree 2. In other dimensions keep q*kappa fixed.
    c = 2 * ring_kappa
    lo, old_hi, alpha = lag.envelope(m, c, u)
    lag.check(alpha > c and b >= 0, "spectral bound and phase")
    hi = lag.up(1 / (3 * (alpha - c)) + 2 / (3 * (alpha + c / 2)), 5)
    lag.check(0 < lo < hi <= old_hi, "improved variance interval")

    step = (hi - lo) / 128
    raw = max(
        lag.part(lo + j * step, lo + (j + 1) * step, T, m, c, u, D, b)
        for j in range(128)
    )
    bias2 = squared_bias_upper(m, c, u)
    cost = 2 * lag.em(m * D * T, 20) * sqrt_upper(hi * bias2)
    lag.check(raw + cost < -delta, name + " clipped correlation")

    c2 = transport_upper(m, c, u, D, b)
    print(name, "alpha_ge", lower(alpha, 7), "U_interval", lower(lo, 5), upper(hi, 5))
    print("  uncut_le", upper(raw), "squared_bias_le", upper(bias2))
    print("  clip_cost_le", upper(cost), "cut_le", upper(raw + cost),
          "certified_delta", lower(delta, 4))
    print("  one_site_rate_ge", lower(2 * delta / (H * CAP**2)))
    print("  C_squared_le", upper(c2), "unrestricted_density_ge",
          lower(delta**2 / (DENSITY_C2 * H), 12))
    if b**2 <= 3 * D**2:
        K = lag.up(NOISE_SD**2 + (1 - lag.em(2 * m * D * H, 21)) / m, 7)
        print("  true_conditional_K_le", upper(K, 7),
              "same_K_density_ge", lower(2 * delta / (H * K)))


if __name__ == "__main__":
    print("h=0.75 t=1.50 noise_sd=0.4 clip=2 C_squared_common=52.8")
    # Order: m, ring kappa, u, D, |b|, target lower bound.
    certify("A", *map(F, ("1.1", "0.3", "0.25", "0.7", "0.9", "0.0049")))
    certify("C", *map(F, ("1.4", "0.2", "0.15", "0.6", "1.05", "0.0487")))
