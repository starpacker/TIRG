"""Check the stationary cross test with exact current and conditional mean.

Use affine linear diffusions with diffusion matrix 2 D I and invariant
N(mean, Sigma). All displayed matrices act on centered variables.
"""

from itertools import product

from sympy import Matrix, Rational, eye, zeros


def verify(volume, scale, spin, n):
    D = Rational(1, volume)
    T = Matrix([[1, 0, 0, 0], [scale, 2, 0, 0],
                [1, scale, 1, 0], [-2, 1, scale, 3]])
    sigma = T*T.T
    W = Matrix([[0, 1, -3, 4], [-1, 0, 1, 3],
                [3, -1, 0, -1], [-4, -3, 1, 0]])*spin
    A = (-D*eye(4) + W)*sigma.inv()
    assert A*sigma + sigma*A.T == -2*D*eye(4)
    x, y = eye(4)[:n, :], eye(4)[n:, :]
    m = x*sigma*y.T*(y*sigma*y.T).inv()*y
    h = x-m
    assert h*sigma*y.T == zeros(n, 4-n)
    bx, by = x*A, y*A
    dF = x*A*y.T
    F, LF = dF*y, dF*by
    dy = by - y*A*y.T*y

    def pair(f, g):
        return (f*sigma*g.T).trace()

    assert pair(bx, F) + pair(m, LF) + pair(h, dF*dy) == 0
    assert pair(bx, bx)+pair(F, F) == 2*pair(bx, F)+pair(bx-F, bx-F)
    assert volume*pair(x, x) == volume*(pair(m, m)+pair(h, h))
    score_x = -x*sigma.inv()
    vx = bx - D*score_x
    gamma = volume*pair(vx, vx)
    assert gamma == volume*pair(bx, bx) - 2*pair(bx, score_x) + D*pair(score_x, score_x)


if __name__ == "__main__":
    cases = list(product((1, 7, 4096), (-2, 0, Rational(1, 3)),
                         (-2, 0, 3), (1, 2, 3)))
    for case in cases:
        verify(*case)
    print(f"PASS: {len(cases)} exact stationary cross tests")
