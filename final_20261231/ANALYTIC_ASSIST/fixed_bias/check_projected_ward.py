"""Exact deterministic checks for PROJECTED_WARD_ZH.md."""
from fractions import Fraction as F

def check(value, msg):
    if not value:
        raise ArithmeticError(msg)

def main():
    center = F('.18')
    radius = F('.005')
    check(2*(center-radius) == F('.35'), 'inner plateau')
    check(2*(center+radius) == F('.37'), 'outer plateau')
    check(2*center**2 < (F(1, 3)-2*radius)**2, 'cross-axis suppression')
    check(2*radius < F(1, 3), 'opposite packet')
    check(2*radius < center and center+radius < 1, 'orthogonality')
    print('pass: three real packets, shell plateau, cross products excluded')
    a = F(1, 25)  # sigma
    b = F(2, 25)  # v
    alpha = (1-a)/2
    terms = (alpha/4-b, F(1, 2)-2*a-2*b, F(1, 2)-a-3*b, alpha/2-a/2-2*b)
    check(terms == tuple(map(F, ('1/25','13/50','11/50','3/50'))), 'exponents')
    check(1-a >= alpha and 2-a-alpha/2 >= alpha/2, 'temporal tests')
    check(min(*terms, a, b-a) == F(1, 25), 'projected bound')
    power = 3/(3+a)
    check(power == F(75, 76) and power*a == 3*(1-power), 'mode count')
    print('pass: projection exponent', a, 'rms frequency lower exponent', power)

if __name__ == '__main__':
    main()
