"""Deterministic full-record checks for STREAM_ZH.md. No time stepping or draws."""

import numpy as np

N = 3
MASS, COUPLING, D, SIGMA = 1.1, 0.3, 0.7, 0.4
PHI, GAP = np.pi / 6, 0.19
LAPLACIAN = 2 * np.eye(N) - np.roll(np.eye(N), 1, axis=0) - np.roll(np.eye(N), -1, axis=0)
RATES, MODES = np.linalg.eigh(MASS * np.eye(N) + COUPLING * LAPLACIAN)


def covariance(delays, sites, s, b, protocol="swap"):
    """All 2n by 2n entries, including different windows, in the harmonic limit."""
    n = len(delays)
    delays, sites = np.asarray(delays), np.asarray(sites).ravel()
    assert len(sites) == 2 * n
    order = (-1) ** np.arange(n)
    times = np.cumsum(delays + GAP) - delays - GAP / 2
    times = np.column_stack((times, times + delays)).ravel()
    angles = np.zeros((n, 2))
    if protocol == "swap":
        angles[np.arange(n), (order + 1) // 2] = s * PHI
    elif protocol == "fixed":
        angles[:, 1] = s * PHI
    elif protocol == "naive":
        angles[:, 1] = s * order * PHI
    else:
        raise ValueError(protocol)
    angles = angles.ravel()
    dt = times[None, :] - times[:, None]
    da = angles[None, :] - angles[:, None]
    matrix = SIGMA**2 * np.eye(2 * n)
    for rate, mode in zip(RATES, MODES.T):
        spatial = np.outer(mode[sites], mode[sites]) / rate
        matrix += spatial * np.exp(-D * rate * abs(dt)) * np.cos(da - b * rate * dt)
    return matrix


def check_reversal():
    h = np.array([0, 0.07, 0.21, 0, 0, 0.17, 0.06, 0])
    sites = np.array([[0, 2], [0, 0], [1, 2], [1, 0], [2, 2], [0, 2], [1, 1], [2, 0]])
    b = 0.8
    hr, sr = h[::-1], sites[::-1, ::-1]
    delta = 0.0
    for s in (-1, 1):
        played = covariance(h, sites, s, b)[::-1, ::-1]
        reflected = covariance(hr, sr, -s, b)
        adjoint = covariance(hr, sr, s, -b)
        delta = max(delta, abs(played - reflected).max(), abs(played - adjoint).max())
        assert delta < 1e-12
        assert abs(played - covariance(hr, sr, s, b)).max() > 0.01
        fixed = covariance(h, sites, s, b, "fixed")[::-1, ::-1]
        np.testing.assert_allclose(fixed, covariance(hr, sr, s, b, "fixed"), atol=1e-12)
    print("Asymmetric reversed times/sites, conditional sign exchange, max error", f"{delta:.3g}")

    # Two adjacent static windows in the middle of the specified eight-window cycle.
    sites = np.zeros_like(sites)
    naive = sum(covariance(h, sites, s, b, "naive") / 2 for s in (-1, 1))
    first, second = naive[6, 8], naive[7, 9]
    assert abs(first - second) > 0.01
    assert abs(second - first * np.cos(2 * PHI)) < 1e-12
    print("Naive mixed first-first and second-second static covariance", f"{first:.8f} {second:.8f}")


def check_sign_and_variance():
    """Deterministic center-only schedule. The direction statistic is a quadratic form."""
    print("n    E[mean B]    n*Var[mean B]    n*Var if independent    symKL/(n b^2)")
    for n in (4, 8, 16, 32, 64, 128):
        h = np.tile([0, 0.25, 0.25, 0], n // 4)
        sites = np.zeros((n, 2), int)
        q = np.zeros((2*n, 2*n))
        k = np.flatnonzero(h)
        q[2*k, 2*k+1] = q[2*k+1, 2*k] = 2 * (-1)**k / n
        b = 0.8
        cov = covariance(h, sites, 1, b)
        opposite = covariance(h, sites, -1, b)
        qc = q @ cov
        mean = np.trace(qc)
        expected = np.sum(MODES[0]**2 * np.exp(-D*RATES*0.25) * np.sin(b*RATES*0.25) / RATES)
        assert abs(mean - expected) < 1e-12
        assert abs(np.trace(q @ opposite) + expected) < 1e-12
        variance = 2 * np.trace(qc @ qc)
        windows = np.repeat(np.arange(n), 2)
        independent = q @ (cov * (windows[None, :] == windows[:, None]))
        iid_variance = 2 * np.trace(independent @ independent)
        assert variance > 0 and abs(variance - iid_variance) > 1e-10
        b_small = 0.1
        p, r = (covariance(h, sites, s, b_small) for s in (1, -1))
        # Half the sum of the two Gaussian KL divergences, with determinants cancelled.
        sym_kl = (np.trace(np.linalg.solve(p, r)) + np.trace(np.linalg.solve(r, p)) - 4*n) / 4
        assert sym_kl > 0
        print(f"{n:3d}  {mean:12.8f}  {n*variance:14.8f}  {n*iid_variance:21.8f}  "
              f"{sym_kl/(n*b_small**2):14.8f}")


if __name__ == "__main__":
    print("Analytic three-site coupled harmonic ring, no trajectory simulation")
    check_reversal()
    check_sign_and_variance()

