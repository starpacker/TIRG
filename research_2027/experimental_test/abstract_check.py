"""Synthetic checks for the abstract odd-sector theorem. No experiment input."""
import math
import numpy as np
from scipy.linalg import expm

a = 1 + math.sqrt(2)
b = 1 + 4*a
rng = np.random.default_rng(20270101)


def sym(x):
    return (x+x.T)/2


def largest(x):
    return np.linalg.eigvalsh(sym(x))[-1]


def upper(x):
    return min((15+2*x)/(15+6*x), (1 + 1/b)*(1 + a*a*x)*math.exp(-x))


def check(L, J):
    # gamma=2, alpha=1. Matrices may be nonnormal.
    I = np.eye(len(L))
    B = I + L
    assert np.linalg.norm(L.T - J@L@J) < 1e-9
    assert largest(B-J) < 1e-9
    Z = np.linalg.inv(a*I - B)
    Y = B@Z
    H0 = sym(Y.T@Y - Z.T@J@Y)
    C0 = sym(Y.T@(I+J)@Y - J)
    assert largest(H0 - a/2*I) < 1e-10
    assert largest(Y.T@Y + Z.T@Z + 2*a*Z.T@(I-J)@Z - I) < 1e-10
    for x in (.01, .1, .5, 1., 2., 3., 4., 5., 7., 10., 15., 25.):
        p = expm(x*L)
        assert np.linalg.norm(J@p - p.T@J) < 1e-9
        assert largest(-J@p - upper(x)*I) < 1e-10
        W = a*a*x
        assert largest(-J@p - math.exp(-x)*(C0 + W*H0)) < 1e-10
        if W >= 2*a:
            assert largest(C0 + W*H0 - (1+1/b)*(1+W)*I) < 1e-10
        if x <= 7.:
            q = math.exp(x/2)*expm(x/2*L)
            assert largest(q.T@H0@q-H0) < 1e-9


def operators():
    count = 0
    for i in (1, 2, 4, 8):
        for j in (1, 3, 7):
            J = np.diag([1.]*i + [-1.]*j)
            for rep in range(25):
                A = rng.normal(size=(i, i))*rng.choice([0., .1, 1., 2.])
                D = rng.normal(size=(j, j))*rng.choice([0., .1, 1., 2.])
                K = rng.normal(size=(i, j))*rng.choice([.01, .1, 1., 10.])
                L = np.block([[-A.T@A, K], [-K.T, -D.T@D-2*np.eye(j)]])
                check(L, J)
                count += 1
    print('abstract nonnormal matrices:', count, 'x 12 times passed')


def ring():
    # Finite Markov approximation of transport with velocity flips.
    for m in (4, 7, 19):
        shift = np.roll(np.eye(m), 1, axis=1)
        eye = np.eye(m)
        J = np.block([[0*eye, eye], [eye, 0*eye]])
        for r in (.5, 1., 3., 10.):
            L = np.block([[r*(shift-eye)-eye, eye], [eye, r*(shift.T-eye)-eye]])
            assert np.max(abs(L.sum(axis=1))) < 1e-12
            check(L, J)
    print('finite Markov rings: 12 x 12 times passed')


def resonance():
    y = 1.5*math.pi
    J = np.diag([1., -1.])
    for x in (.5, 1., 2., 4., 5., 8., 10., 15., 20., 50., 100.):
        w = math.hypot(1., y/x)
        B = np.array([[1., w], [-w, -1.]])
        # Remove the common exponential so that long times remain resolvable.
        factor = largest(-J@expm(x*B))
        d = -x/y
        assert abs(factor - (math.hypot(1., d) - d)) < 1e-8
        assert factor >= 4*x/(3*math.pi)
        kappa = math.exp(-x)*factor
        assert kappa <= upper(x)
        print(f'x={x:5g}  upper={upper(x):.10g}  telegraph={kappa:.10g}')


if __name__ == '__main__':
    operators()
    ring()
    resonance()
    print('All checks passed. No experimental files read.')
