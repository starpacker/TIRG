"""Elementary deterministic checks for SUBPOWER_ZH.md."""
from fractions import Fraction as F
from math import ceil, log, sqrt


def check():
    # If p*omega >= ell and A=exp(40 omega), near-shell loss A^(-p/2)
    # contributes at most exp(-20 ell), before a factor exp(O(omega)).
    assert 40 / 2 > 12
    # Far-shell frequency weights multiply (1+|q|)^(2p+4).
    # Sum over doubling shells whose first radius is A^(-1/2).
    for p in range(1, 1001):
        n = 8*p + 20
        assert 2*p + 7 - n <= -2
        first_power = F(3-n) + F(2*p+4, 2) - F(2*p+7-n, 2)
        assert first_power == F(3-n, 2)
        assert -40 * first_power >= 12*p
        assert 4*p + 6 <= n
    # Representative elementary growth identities. No field integration.
    for ell in [13., 20., 100., 1e3, 1e5, 1e8, 1e12]:
        p = ceil(sqrt(ell / log(ell)))
        omega = sqrt(ell * log(ell))
        assert p * omega >= ell * (1-1e-14)
        assert p * log(p * ell) <= 4 * omega
        rho = F(1, int(ell))
        theta = (1-rho)/(1+rho)
        assert 9 * (1-theta) * (int(ell)-1) <= 18
    assert 44 * F(1, 10**7) < F(1, 4000)
    # Absorption: N <= c0*I and h*I <= (C+hB+h^2 B)D+h^2 B N.
    # Thus h B c0 <= 1/2 suffices.
    print('OK: product, shell and conditional-variance exponents.')


if __name__ == '__main__':
    check()
