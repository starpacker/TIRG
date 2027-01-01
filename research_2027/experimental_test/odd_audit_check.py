"""Synthetic operator checks for sign-reversing equilibrium. No data access."""
import math
import numpy as np
from scipy.linalg import expm


def weights(A):
    return 1 - .9*np.outer(A, A)


def check_chain():
    # A circulating four-state ring with odd parity given by spatial reflection.
    n = 4
    reverse = (-np.arange(n)) % n
    J = np.eye(n)[reverse]
    G = 2.1*np.roll(np.eye(n), 1, axis=1) + .1*np.roll(np.eye(n), -1, axis=1) - 2.2*np.eye(n)
    assert np.allclose(G.T, J @ G @ J)
    odd = (np.eye(n)-J)/2
    edge = expm(.37*G)
    x, y = np.indices((n, n)).reshape(2, -1)
    rev_edges = reverse[y]*n + reverse[x]
    R = np.eye(n*n)[rev_edges]
    law = edge[x,y] / n
    assert np.allclose(law, law[rev_edges])
    lift = np.eye(n)[x]
    U = (lift.T * law) * n
    signed = np.array([1., -1., -1., -1.])
    A = ((signed[x] != signed[y]).astype(float) - .22)/.78
    assert np.allclose(A, R @ A)
    rootlaw = np.sqrt(law)
    def balanced(M):
        return M * rootlaw[:, None] / rootlaw[None, :]
    for gap in (0., .01, .1, .5, 1., 2., 5.):
        P = expm(gap*G)
        K = P[y] @ U
        assert np.allclose(R @ K, lift @ J @ P @ U)
        eta = np.linalg.norm(odd @ expm(gap*G/2), 2)**2
        kappa = max(0., -np.linalg.eigvalsh(J @ P)[0])
        assert kappa <= eta + 1e-12
        T = K * weights(A)
        RT = balanced(R @ T)
        assert np.allclose(RT, RT.T)
        opnorm = np.linalg.norm(balanced(T), 2)
        assert opnorm <= 1 + .9 * kappa + 1e-12
        e = law @ np.linalg.matrix_power(T, 18) @ np.ones(n*n)
        assert e <= (1 + .9 * kappa)**18 + 1e-12
    print('odd ring: 7 gaps, 4 states, 16 marked edges, 18 factors passed')


def free_bound(t):
    r = math.exp(-t)
    return (1 - 4*r + (3 + 2*t)*r*r) / (2*t - 3 + 4*r - r*r)


def check_modes():
    # gamma=1. Direct matrix exponential and endpoint noise covariance.
    count = 0
    for t in np.geomspace(.1, 100, 45):
        u = free_bound(t)
        r = math.exp(-t)
        b = np.array([1-r, r])
        d = np.array([[2*t-3+4*r-r*r, (1-r)**2], [(1-r)**2, 1-r*r]])
        c = b @ np.linalg.solve(d, b)
        assert abs(c/(1+c)-u) < 5e-11
        for omega in np.r_[np.geomspace(.004, 20, 70), .499999, .5, .500001]:
            m = expm(t*np.array([[0, omega], [-omega, -1.]]))
            D = np.eye(2) - m @ m.T
            B = m[:, 1]
            c = B @ np.linalg.solve(D, B)
            result = c/(1+c)
            assert 0 <= result <= u + 1e-7, (t, omega, result, u)
            # For the same physical interval t, now check kappa(t) directly.
            z = .25 - omega**2
            w = math.sqrt(abs(z))
            d = (.5*t if z == 0 else
                 .5*(math.sinh(t*w) if z > 0 else math.sin(t*w))/w)
            pref = math.exp(-t/2)
            predicted = pref / (math.hypot(1., d) + d)
            actual = -np.linalg.eigvalsh(np.diag([1., -1.]) @ m.T)[0]
            upper = pref * (math.hypot(1., t/(2*math.pi)) + t/(2*math.pi))
            assert abs(actual - predicted) < 1e-10 and actual <= upper + 1e-10
            count += 1
    print('harmonic Gaussian score and signed spectrum checks:', count, 'passed')
    for t in (1, 5, 10, 20, 50, 100):
        r = math.exp(-t)
        d = 2*t - 3 + 4*r - r*r
        lower = -.5/math.e * math.expm1(-2*(1-r)**2/d)
        upper = math.exp(-t) * (math.hypot(1., t/math.pi) + t/math.pi)
        print(f'gamma*g={2*t:3}  F={free_bound(t):.10f}  eta free-mode lower={lower:.10f}  kappa upper={upper:.3g}')


if __name__ == '__main__':
    check_chain()
    check_modes()
    print('All checks passed. No experimental files read.')
