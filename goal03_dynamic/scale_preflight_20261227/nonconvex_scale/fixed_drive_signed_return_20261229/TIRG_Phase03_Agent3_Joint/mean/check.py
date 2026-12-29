"""Small-dimensional checks of public-predictor and centering identities.

This is an algebra test. It does not approximate the continuum SPDE.
"""
import numpy as np

rng = np.random.default_rng(20261229)


def sq(a):
    return float(np.sum(a * a))


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=3e-11, atol=1e-10)


def check(n, low, N):
    draw = rng.standard_normal
    I = np.eye(n)

    def positive():
        basis = draw((n, n))
        return I * 0.5 + basis @ basis.T / n

    P, S = positive(), positive()
    A, B, C = [draw((n, n)) for _ in range(3)]
    D, E = [draw((low, n)) for _ in range(2)]
    K, K0 = P @ D.T, S @ E.T
    U, V = np.linalg.inv(P), np.linalg.inv(S)
    dP = A @ P + P @ A.T + 2 * I - K @ K.T / 2
    dS = B @ S + S @ B.T + 2 * I - K0 @ K0.T / 2
    dU = -U @ dP @ U
    same(dU, -U @ A - A.T @ U - 2 * U @ U + D.T @ D / 2)

    # Eq. (6), computed independently from tr(VP)-logdet(VP)-n.
    drelative = V @ dP - V @ dS @ V @ P
    derivative = np.trace(drelative - np.linalg.solve(V @ P, drelative))
    L = np.linalg.cholesky(P)
    J = (V - U) @ L
    Dgain = K - K0
    expected = (
        -2 * sq(J) + 2 * np.sum(J * ((A - B) @ L))
        - np.trace(Dgain.T @ V @ Dgain) / 2 + sq((D - E) @ L) / 2
    )
    same(derivative, expected)

    # Eq. (12), matrix identity before Young's inequality.
    smax = 0.4 / np.linalg.norm(P + S, ord=2)
    s = rng.uniform(0.01, 1.0) * smax
    W = np.linalg.inv(I - s * (P + S))
    x = draw(n)
    v = W @ x
    direct = 2 * v @ C @ x + s * v @ (dP + dS) @ v
    expected = (
        2 * v @ C @ v + 2 * s * v @ ((A - C) @ P + (B - C) @ S) @ v
        + 4 * s * sq(v) - s * (sq(K.T @ v) + sq(K0.T @ v)) / 2
    )
    same(direct, expected)

    # Chebyshev extrapolation via the barycentric weights.
    j = np.arange(N + 1)
    bounds = np.array([smax / N**2, smax])
    nodes = bounds.mean() + (bounds[1] - bounds[0]) * np.cos(j * np.pi / N) / 2
    a = (-1.)**j / nodes
    a[[0, -1]] *= 0.5
    a /= a.sum()
    same(np.abs(a).sum(), np.cosh(N * np.arccosh((N**2 + 1) / (N**2 - 1))))
    approx = (a[:, None, None] * np.linalg.inv(I - nodes[:, None, None] * (P + S))).sum(axis=0)
    assert np.linalg.norm(approx - I, ord=2) < 8 * 0.4**(N+1) + 1.e-12

    # Eq. (18), Itô drift of the moving-center correction.
    R = rng.uniform(2., 10.)
    Z, rH, rL = draw(n), draw(n), draw(low)
    gain_diff = draw((n, low)) - K
    delta = D @ Z + rL
    drift_Z = A @ Z + rH - K @ delta / 2
    noise_Z = gain_diff / (np.sqrt(2) * R)
    direct = R**2 / 2 * (
        2 * Z @ U @ drift_Z + Z @ dU @ Z + np.trace(noise_Z.T @ U @ noise_Z)
    )
    expected = (
        R**2 * (-sq(U @ Z) + Z @ U @ rH + (sq(rL) - sq(delta)) / 4)
        + np.trace(gain_diff.T @ U @ gain_diff) / 4
    )
    same(direct, expected)

    # Single P metric and continuous Z drift in §6.
    W = np.linalg.inv(I - s * P)
    v = W @ Z
    same(
        2 * v @ drift_Z + s * v @ dP @ v,
        2 * v @ A @ v + 2 * s * sq(v) - s * sq(K.T @ v) / 2
        + 2 * v @ rH - v @ K @ delta,
    )


if __name__ == "__main__":
    for size in (2, 3, 7, 12):
        for number in range(64):
            check(size, 1 + number % 9, (8, 16, 32, 64)[number % 4])
    print("PASS 256 real matrix cases, seed 20261229")
    print("PASS noncommuting Riccati comparison (6), two-metric identity (12)")
    print("PASS Chebyshev extrapolation, degrees 8, 16, 32, 64")
    print("PASS centering correction (18), one-metric identity in section 6")
