"""Integer/rational certificate for the one-sided quartic Hardy estimate."""
from fractions import Fraction as F
from math import isqrt

C = F(29, 4)
alpha = F(7, 10)
N, M = 1000, 10**9


def floor_scaled_sqrt(x):
    assert x >= 0
    n = isqrt(x.numerator * M * M // x.denominator)
    assert n * n <= M * M * x < (n + 1) ** 2
    return F(n, M)


def upper_G(s):
    w = 1 - s
    r = floor_scaled_sqrt(abs(w))
    return w**2 + 3 - 4 * (r if w >= 0 else -r - F(1, M))


def certificate():
    # s <= 1/10: Phi(s) = 5*s^2; sqrt(.9) >= .94.
    assert F(94, 100)**2 < F(9, 10)
    assert 1 + 2 / (1 + F(94, 100))**2 < 5 - 25 / C
    # [1/10,3]: linearly increasing on each subinterval.
    phi = F(5, 100)
    for i in range(N // 10 + 1, 3 * N + 1):
        G = upper_G(F(i, N))
        assert phi > G
        slope = floor_scaled_sqrt(4 * C * (phi - G))
        assert phi >= G + slope**2 / (4 * C)
        phi += slope / N
    # s >= 3: Phi(s) = a*s^2; (G(s)-s^2) <= 4*sqrt(2)-2 < 4.
    a = phi / 9
    assert F(12, 5) < a < F(5, 2)
    assert F(3, 2)**2 > 2
    assert a - a**2 / C > 1 + F(4, 9)
    # y=0: Phi(w)=2*w^2, G=w^2.
    assert 2 - 4 / C > 1
    # Strict absorption after integrating the weighted inequality.
    assert 1 / (alpha * (1 + alpha)) - C / (3 * (1 + alpha)**2) == F(25, 6069)
    # Spatial Sobolev exponent when the conditional bad volume is h^(3+alpha) ell^(4*alpha).
    power = 1 + F(2, 3) * (3 + alpha)
    assert 2 / power == F(15, 26)
    assert F(2, 3) * 4 * alpha / power == F(7, 13)
    print('Verified 2900 exact rational intervals, both tails and y=0.')
    print('Phi(3)/9 =', a, 'Hardy C =', C, 'alpha =', alpha)


if __name__ == '__main__':
    certificate()
