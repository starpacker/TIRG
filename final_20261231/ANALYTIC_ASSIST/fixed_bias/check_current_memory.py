"""Exact algebra for the Poisson current / deformation split."""
from fractions import Fraction as F

def check(ok, note):
    if not ok:
        raise ArithmeticError(note)

def main():
    d = F(1,25)
    projected = d/2
    nonlinear = projected/3
    check(projected==F(1,50) and nonlinear==F(1,150),'projection exponents')
    check(2*projected==F(1,25) and 2*nonlinear==F(1,75),'time costs')
    check((2+4)*F(1,3)==2 and (2+1)*F(1,3)==1,'Holder product')
    # delta, sigma, alpha, J as powers of delta
    alpha = (1-d)/2
    J = -alpha/2
    check(1>=alpha and min(1+J,1)>=alpha/2 and 1>=alpha/4,'source errors')
    check(6*F('.0972')/F('.10') < 9 and F('.15') > F('.10'),'gradient energy')
    print('pass: L2 flux exponent', projected, 'deformation exponent', nonlinear)
    print('pass: integrated time exponents', 2*projected, 2*nonlinear)

if __name__ == '__main__':
    main()
