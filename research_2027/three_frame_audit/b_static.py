"""Exact certificate for the three static B bounds on all rings N >= 9.

Run with Python 3, standard library only. Proof and conventions: B_STATIC_ZH.md.
"""
from fractions import Fraction as Q
from math import factorial


MASS, KAPPA, U = Q(4, 5), Q(9, 20), Q(2, 5)
A = MASS + 2 * KAPPA
N_MIN, P, CUT, DEPTH = 9, 6, 10, 160
GRID = 10**24
INDICES = range(CUT + 1)


def down(x):
    return Q((x * GRID) // 1, GRID)


def up(x):
    return -down(-x)


def moment_bounds():
    # r_k = I_{k+1}/I_k, M_k = I_k/I_0. Start with 0 <= r_DEPTH <= (DEPTH+1)/A.
    lo, hi = Q(0), (DEPTH + 1) / A
    ratios = []
    for k in reversed(range(DEPTH)):
        lo, hi = (k + 1) / (A + 2 * U * hi), (k + 1) / (A + 2 * U * lo)
        ratios.append((down(lo), up(hi)))
    lower, upper = [Q(1)], [Q(1)]
    for left, right in reversed(ratios):
        if len(lower) > 2 * (CUT + 1) + 3:
            break
        lower.append(down(lower[-1] * left))
        upper.append(up(upper[-1] * right))
    return lower, upper


def coeff(mode, i):
    return KAPPA**(2 * i + mode) / (factorial(i) * factorial(i + mode))


def one_edge_upper(mode, weight, upper):
    # tr(s^weight T_mode), weight in {0,1}; n=CUT+1 is the first omitted term.
    def term(i):
        return coeff(mode, i) * upper[2 * i + mode + weight]

    ratio = KAPPA**2 / (U * (CUT + 2))
    if not (0 < ratio < 1):
        raise ArithmeticError("invalid tail ratio")
    tail = term(CUT + 1) / (1 - ratio)
    return up(sum(term(i) for i in INDICES) + tail), up(tail)


def cycle(modes, twice_weights, moments):
    """Truncated cycle, with s^(twice_weights[j]/2) AFTER edge j."""
    product = None
    for j, mode in enumerate(modes):
        step = mode + modes[(j + 1) % len(modes)] + twice_weights[j]
        if step % 2:
            raise ArithmeticError("moment must have integer order")
        matrix = [[coeff(mode, i) * moments[i + k + step // 2]
                   for k in INDICES] for i in INDICES]
        if product is None:
            product = matrix
        else:
            columns = list(zip(*matrix))
            product = [[sum(x * y for x, y in zip(row, col))
                        for col in columns] for row in product]
    return sum(product[i][i] for i in INDICES)


def decimal(x, upper=True, digits=15):
    # Outward decimal output. The pass/fail tests below use the rational values.
    scale = 10**digits
    z = -((-x * scale) // 1) if upper else (x * scale) // 1
    whole, frac = divmod(z, scale)
    return f"{whole}.{frac:0{digits}d}"


def main():
    low, high = moment_bounds()
    t0, e0 = one_edge_upper(0, 0, high)
    s0, es = one_edge_upper(0, 1, high)
    t1, _ = one_edge_upper(1, 0, high)
    s1, _ = one_edge_upper(1, 1, high)
    t2, _ = one_edge_upper(2, 0, high)
    rho = max(t1, t2)
    d, e = max(t0, s0), max(e0, es)

    def zero_upper(n, weight):
        finite = cycle([0] * n, [2 * weight] + [0] * (n - 1), high)
        return up(finite + n * d**(n - 1) * e)

    power_low = down(cycle([0] * P, [0] * P, low))
    power_high = zero_upper(P, 0)
    lam_low = down(power_low / zero_upper(P - 1, 0))
    lam_high = up(power_high / lam_low**(P - 1))
    gamma = up(t0 - lam_low)
    if not (0 < max(gamma, rho) < lam_low <= lam_high and P + 2 <= N_MIN):
        raise ArithmeticError("spectral bounds or exponents invalid")

    exp0 = (A + 2 * U * high[1]) / MASS
    exp1 = exp0 / MASS
    angular = (rho / lam_low)**(N_MIN - 1) / lam_low
    z_high = up(1 + (gamma / lam_low)**N_MIN + angular * exp0)
    u_high = up(zero_upper(P, 1) / lam_low**P + angular * exp1)

    def correlation_lower(distance):
        # sqrt(s) at both changes of angular mode.
        modes = [1] * distance + [0] * P
        weights = [0] * (distance - 1) + [1] + [0] * (P - 1) + [1]
        mixed_low = down(cycle(modes, weights, low))
        numerator = down(mixed_low - gamma**P * t1**(distance - 1) * s1)
        if numerator <= 0:
            raise ArithmeticError("mixed lower bound must be positive")
        return mixed_low, down(numerator / (lam_high**(P + distance) * z_high))

    j1, c1_low = correlation_lower(1)
    j2, c2_low = correlation_lower(2)

    print(f"m={MASS} kappa={KAPPA} u={U} a={A} N>={N_MIN}")
    print(f"p={P} cut={CUT} depth={DEPTH} grid={GRID}")
    print(f"M1 in [{decimal(low[1], False)}, {decimal(high[1])}]")
    print(f"one-edge tail <= {decimal(e, digits=24)}")
    print(f"lambda in [{decimal(lam_low, False)}, {decimal(lam_high)}]")
    print(f"gamma <= {decimal(gamma)}   rho <= {decimal(rho)}")
    print(f"Z/lambda^N <= {decimal(z_high)}")
    print(f"mixed trace J1 >= {decimal(j1, False)}")
    print(f"mixed trace J2 >= {decimal(j2, False)}")
    print(f"U <= {decimal(u_high)}")
    print(f"C1 >= {decimal(c1_low, False)}")
    print(f"C2 >= {decimal(c2_low, False)}")
    if not (u_high <= Q(45868, 100000) and c1_low >= Q(91, 1000)
            and c2_low >= Q(180, 10000)):
        raise ArithmeticError("requested inequalities not certified")
    print("PASS  U <= 0.45868 and C1 >= 0.09100 and C2 >= 0.0180 for every N >= 9")


if __name__ == "__main__":
    main()
