"""Rational checks for the local response tradeoff."""
from fractions import Fraction as F
from check_two_band_ward import main as bands

def main():
    bands()
    a = F(13,24)
    def exponent(p):
        return a*(4-p)/2
    if not (exponent(2)==a and exponent(3)==F(13,48) and exponent(4)==0):
        raise ArithmeticError('weighted moment interpolation')
    if not 2*a<3:
        raise ArithmeticError('Bessel zero term')
    print('pass: frequency exponents at p=2,3,4', *(exponent(p) for p in (2,3,4)))

if __name__=='__main__':
    main()
