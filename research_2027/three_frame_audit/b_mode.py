"""Rational all-mode certificate on the B rings. See B_MODE_ZH.md."""
from fractions import Fraction as Q
from math import factorial

import b_static as st
from b_static import cycle, decimal, down, one_edge_upper, up


P, N = 8, st.N_MIN
C, R = Q(458661, 10**6), Q(19843, 10**5)
D0, D1 = Q(236, 100), Q(9, 10)


def exp_upper(j, high):
    # Bound E_nu[s^j exp(2 kappa s)] by summing the two parity series.
    t = 2 * st.KAPPA

    def term(k):
        return t**k * high[k + j] / factorial(k)

    ratio = t**2 / (2 * st.U * 23)
    if not 0 < ratio < 1:
        raise ArithmeticError("exponential tail ratio")
    return up(sum(term(k) for k in range(22)) + (term(22) + term(23)) / (1 - ratio))


def main():
    low, high = st.moment_bounds()
    (t0, e0), (s0, f0), (t1, e1), (s1, f1) = (
        one_edge_upper(l, j, high) for l in (0, 1) for j in (0, 1))
    t2 = one_edge_upper(2, 0, high)[0]
    t3 = one_edge_upper(3, 0, high)[0]
    d, e = max(t0, s0, t1, s1), max(e0, e1, f0, f1)

    def bounds(modes, weights):
        n = len(modes)
        lower = down(cycle(modes, weights, low))
        upper = up(cycle(modes, weights, high) + n * d**(n - 1) * e)
        return lower, upper

    a, b = bounds([0] * P, [0] * P)
    prev_upper = bounds([0] * (P - 1), [0] * (P - 1))[1]
    L = down(a / prev_upper)
    H = up(b / L**(P - 1))
    gamma, rho = t0 - L, max(t1, t2)
    g, q = up(gamma / L), up(rho / L)
    q2 = up(max(t2, t3) / L)
    if not (0 < L <= H and 0 < g < q < 1 and 0 < R <= q and 0 < q2 < q):
        raise ArithmeticError("spectral or geometric bound")

    # Principal coefficients c_j, for j=0,1,2.
    u, v = bounds([0] * P, [2] + [0] * (P - 1))
    c = [(down((u - gamma**(P - 1) * s0) / H**P), up(v / L**P))]
    for j in (1, 2):
        weights = [0] * (j - 1) + [1] + [0] * (P - 1) + [1]
        u, v = bounds([1] * j + [0] * P, weights)
        c.append((down((u - gamma**P * t1**(j - 1) * s1) / H**(P + j)),
                  up(v / L**(P + j))))
    if not all(0 < lo <= hi for lo, hi in c):
        raise ArithmeticError("principal interval")

    # Uniform deviation from C R^j by a second-order expansion at R.
    (l0, h0), (l1, h1), (_, h2) = c
    err0 = max(abs(h0 - C), abs(l0 - C))
    err1 = max(abs(h1 - R * l0), abs(l1 - R * h0))
    err2 = h2 - 2 * R * l1 + R**2 * h0
    if err2 < 0:
        raise ArithmeticError("second spectral moment")
    flat = err0 * (1 + R) / (1 - R) + 2 * err1 / (1 - R)**2 + 2 * err2 / (1 - q)**3

    # Account for all angular sectors, finite-ring residuals, and normalization.
    F0, F1 = exp_upper(0, high), exp_upper(1, high)

    def single_lower(l, j):
        return down(sum(st.coeff(l, n) * low[2 * n + l + j] for n in st.INDICES))

    nonzero0 = F0 - single_lower(0, 0)
    nonzero1 = F1 - single_lower(0, 1)
    higher1 = nonzero1 - 2 * single_lower(1, 1)
    if not (0 < nonzero0 and 0 < higher1 <= nonzero1):
        raise ArithmeticError("angular sums")
    z = g**N + q**(N - 1) * nonzero0 / L
    angular = q**(N - 1) * higher1 / (L * (1 - q2 / q))
    residual = g**(N - 1) * s0 / L + q**(N - 1) * nonzero1 / L
    residual += 2 * s1 / L * g * q**(N - 1) / (q - g) + angular
    omitted = 2 * h2 * q**(N - 2) / (1 - q)
    before_z = up(flat + residual + omitted)
    error = up(before_z + z * C * (1 + R) / (1 - R))
    neighbor = up(h1 + h2 * q**(N - 3) + angular
                  + s1 / L * (g**(N - 1) + g * q**(N - 2)))

    def reference(x):
        return C * (1 - R**2) / (1 - 2 * R * x + R**2)

    # The reference defect is increasing and convex in cos(theta).
    if 2 * R * D0 <= D1 * (1 + R**2):
        raise ArithmeticError("reference monotonicity")
    signed_lower = down((D0 + D1) * (reference(-1) - error) - 1)
    defect = up(max((D0 - D1 * x) * (reference(x) + before_z) - 1 for x in (-1, 1)))
    print(f"N >= {N}, p={P}, cut={st.CUT}, depth={st.DEPTH}")
    print(f"C={C}   R={R}   d={D0} - {D1} cos(theta)")
    print(f"g <= {decimal(g)}   q <= {decimal(q)}")
    for j, (lo, hi) in enumerate(c):
        print(f"c{j} in [{decimal(lo, False)}, {decimal(hi)}]")
    print(f"principal Fourier error <= {decimal(flat)}")
    print(f"finite-ring residual <= {decimal(residual)}")
    print(f"omitted tail <= {decimal(omitted)}")
    print(f"Z/lambda^N - 1 <= {decimal(z)}")
    print(f"|x_k - x_ref| <= {decimal(error)}")
    print(f"C1 <= {decimal(neighbor)}")
    print(f"d x_k - 1 in [{decimal(signed_lower, False)}, {decimal(defect)}]")
    if not (neighbor <= Q(911, 10000) and 0 < signed_lower <= defect <= Q(12, 10000)):
        raise ArithmeticError("mode certificate failed")
    print("PASS  C1 <= 0.0911 and 0 < d x_k - 1 <= 0.0012 for all modes")


if __name__ == "__main__":
    main()
