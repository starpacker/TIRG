"""Exact checks for the odd-product risk bound. No project data or samples."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import json

assert __debug__


def alternating(terms):
    # Prefixes through an odd and an even index, respectively.
    assert len(terms) % 2 == 1
    assert all(x*y < 0 and abs(x) >= abs(y)
               for x, y in zip(terms[-4:], terms[-3:]))
    return sum(terms[:-1]), sum(terms)


def pi_bound():
    def atan(k):
        return alternating([F((-1)**i, k**(2*i+1)*(2*i+1)) for i in range(43)])
    x, y = atan(5)
    a, b = atan(239)
    return 16*x-4*b, 16*y-4*a


def scaled(x, scale, up=False):
    return -((-x*scale)//1) if up else (x*scale)//1


def root_sign(a):
    # H = erfc(sqrt(a/2)) - exp(-a).
    assert 1 < a < 2
    p, q = pi_bound()
    d = 10**55
    lo = F(isqrt(scaled(2*a/q, d*d)), d)
    hi = F(isqrt(scaled(2*a/p, d*d))+1, d)
    assert 0 < lo**2 < 2*a/q < 2*a/p < hi**2
    l, h = alternating([(-a/2)**i/(factorial(i)*(2*i+1)) for i in range(53)])
    u, v = alternating([(-a)**i/factorial(i) for i in range(53)])
    assert 0 < l < h
    return [scaled(1-hi*h-v, 10**40), scaled(1-lo*l-u, 10**40, True)]


def threshold():
    a = '1.536397113581659650205760897553'
    b = '1.536397113581659650205760897554'
    left, right = root_sign(F(a)), root_sign(F(b))
    assert left[1] < 0 < right[0]
    return dict(alpha_bracket=[a, b], H_times_1e40=[left, right])


def cases(n):
    # Compositions over neutral, +/- log 2 and +/- log 3 states. Fully
    # singular states never contribute to the product overlap.
    for i in range(n+1):
        for j in range(n-i+1):
            for k in range(n-i-j+1):
                t = n-i-j-k
                for l in range(t+1):
                    m = t-l
                    mult = comb(n, i)*comb(n-i, j)*comb(n-i-j, k)*comb(t, l)
                    p, q = 8**j*2**k*9**l, 2**j*8**k*9**m
                    # Independent computation by direct minimum and by Cauchy
                    # characteristic function on the two-frequency group.
                    f = F(2)**(j-k)*F(3)**(l-m)
                    val = 4**(j+k)*3**(l+m)*min(f, 1/f)
                    assert val.denominator == 1 and val == min(p, q)
                    yield i, j+k, l+m, mult*10**i*min(p, q)


def grid(n, lower, g=20):
    # M masses in 1/g units on z = 0, 3/5, 4/5, 1.
    coefficients = {}
    for i, j, k, val in cases(n):
        c = (i, j, k)
        coefficients[c] = coefficients.get(c, 0) + val
    checked = exact = extended = 0
    for a in range(g+1):
        for b in range(g-a+1):
            for singular in range(g-a-b+1):
                zero = g-a-b-singular
                m = F(9*a+16*b+25*singular, 25*g)
                if m == 1 or n*m > (1-m)*lower:
                    continue
                overlap = F(sum(val*zero**i*a**j*b**k
                                for (i, j, k), val in coefficients.items()), (10*g)**n)
                upper = (1-m)**n
                assert overlap <= upper
                assert (overlap == upper) == (a+b == 0)
                checked += 1
                exact += overlap == upper
                extended += n*m > 1-m
    return dict(eligible=checked, equality=exact, above_one=extended)


def counterexample():
    n, z = 25, F(1, 4)
    p = (1+z)/2
    risk = sum(comb(n, j)*p**j*(1-p)**(n-j) for j in range((n+1)//2))
    rhs = (1-z*z)**n/2
    assert risk-rhs > F(138, 10**6)
    return dict(N=n, z=str(z), alpha=str(n*z*z/(1-z*z)),
                risk=str(risk), comparison=str(rhs), gap=str(risk-rhs))


def run():
    r = threshold()
    return dict(threshold=r,
                finite_grid={n: grid(n, F(r['alpha_bracket'][0]))
                             for n in [1, 3, 5, 7, 9]},
                outside=counterexample())


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
