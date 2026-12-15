"""Independent point check of the Gaussian divergence in the mixed coupling.

Use a real orthonormal basis in conjugate Fourier coordinates. No random
draws, stored samples or physical trajectories are needed. This numerical
identity at a deterministic point is not a bound on an integral.
"""
import numpy as np
from mixed import dot, force, k, mean, n, noise, pack, q


def check():
    evaluate = noise(1 + .4*k)
    indices = np.arange(n)
    z = pack(.8*np.sin(1.3*indices) + .3*np.cos(indices))/np.sqrt(q) + mean
    N, residual = evaluate(z)
    eye = np.eye(n)
    basis = np.stack([pack(y) for y in eye])*np.sqrt(.5)
    basis[61, 61] = 1
    np.testing.assert_allclose(basis @ basis.conj().T, eye, atol=1e-14)
    a = q*(z-mean)
    B = N@N + 2*N
    divB = np.zeros(n, complex)
    divN = np.zeros(n, complex)
    laplaceN = np.zeros_like(N)
    grad2 = 0.
    div = 0.
    for y in basis:
        def evaluate_line(s):
            point = z + s*y
            mat, res = evaluate(point)
            return mat, dot(y, res - force(point) - q*(point-mean))

        plus, wp = evaluate_line(1)
        minus, wm = evaluate_line(-1)
        _, wp2 = evaluate_line(2)
        _, wm2 = evaluate_line(-2)
        # N is quadratic, so its directional derivatives are exact in
        # real arithmetic at unit step, without a small step limit.
        deriv = (plus-minus)/2
        grad2 += dot(deriv, deriv)
        laplaceN += plus + minus - 2*N
        divN += deriv@y
        divB += (deriv@N + N@deriv + 2*deriv)@y
        # The degree-four centered stencil sends s^5 to -4. Restore
        # four times the fifth coefficient from N_2(y)^2 Q y.
        div += (8*(wp-wm) - wp2 + wm2)/12
        quadratic = (plus+minus)/2 - N
        div += 4*dot(y, quadratic@quadratic@(q*y))

    # Full symmetry of the real derivative tensor of N gives
    # div div B = 2 (I+N):Delta N + |div N|^2 + |grad N|^2.
    double = (dot(a, B@a) - np.trace(q[:, None]*B).real - 2*dot(a, divB)
              + 2*dot(eye + N, laplaceN) + dot(divN, divN) + grad2)
    single = dot(a, residual - force(z) - a) - div
    print('Gaussian divergence, double divergence, difference',
          single, double, single-double)
    np.testing.assert_allclose(single, double, rtol=0, atol=1e-10)


if __name__ == '__main__':
    check()
