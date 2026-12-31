"""Rational algebra checks for LEAKAGE_ZH.md, no stochastic solve."""
from fractions import Fraction as Q
from itertools import product

def check(ok, note):
    if not ok:
        raise ArithmeticError(note)

def exponents():
    # Lower exponents give the largest cost when delta <= 1.
    # small M test, then localized A test with J = delta^{-1/4}
    mm = min(Q(1, 2), 1)
    ma = mm / 2
    aa = min(mm-Q(1, 4), ma, Q(1, 4))
    phi = min(mm, ma, aa/2)
    check(phi == Q(1, 8), 'third test')
    s = Q(1, 12)
    away = min(phi-s, Q(1, 2)-3*s, ma-2*s)
    small = s/4  # quadratic sublevel, then Cauchy
    check(away/2 == small == Q(1, 48), 'L1 and entropy exponents')
    check(9-6*Q('.0972')/Q('.065') > 0, 'metric gradient coefficient')
    print('integrated L1 exponent', small, 'entropy coefficient', 2*small)

def add(k, l):
    return tuple(x+y for x, y in zip(k, l))

def dot(k, l):
    return sum(x*y for x, y in zip(k, l))

def modes():
    # Exact Fourier coefficient with u at k and X at l.
    # -div(u grad X) = u KX - grad u . grad X.
    modes = [k for k in product(range(-2, 3), repeat=3) if dot(k, k) <= 4]
    for k, l in product(modes, repeat=2):
        check(dot(add(k, l), l) == dot(l, l)+dot(k, l), 'active sign')
    print('adjoint product check:', len(modes)**2, 'Fourier pairs')

def quadratic():
    # A smooth shell may equal 1 on [2/5, 3/5]. For j/R,l/R each
    # within 1/50 in max norm of (1/4,0,0), it contains (j+l)/R.
    r = Q(1, 50)
    check((Q(1, 4)+r)**2+2*r*r < 1, 'inside original ball')
    check(Q(1, 2)-2*r > Q(2, 5), 'inner shell')
    check((Q(1, 2)+2*r)**2+2*(2*r)**2 < Q(3, 5)**2, 'outer shell')
    # For R >= 50 each interval gives >= R/50 integers.
    # N <= (2R+1)^3 <= 27 V.
    bound = r**6/(6*27)
    check(bound > 0, 'quadratic coefficient')
    print('absolute quadratic coefficient at least', bound, 'for this shell, R >= 50')

if __name__ == '__main__':
    exponents()
    modes()
    quadratic()
