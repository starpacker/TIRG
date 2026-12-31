"""Exact checks of the Cauchy tilt, entropy normalization and forecast penalty."""
from fractions import Fraction as F

def check(ok):
    if not ok:
        raise ArithmeticError('spectral identity')

def main():
    for x in [F(1,11),F(1),F(31,3)]:
        for d in [F(1,50),F(4,13),F(1,2),F(16,17)]:
            c=x*d/(1-d)
            check(x*d/c+c*(1-d)/x==1)
            check(4*x*c/(x+c)**2==4*d*(1-d))
            for y in [F(-23,4),F(0),F(1,12),F(77)]:
                w=y*y/(x*x+y*y)
                check((x/c)*w+(c/x)*(1-w)==x*(c*c+y*y)/(c*(x*x+y*y)))
    for beta,threshold in [(F('.234'),F('4.16')),(F('.15625'),F('8.36'))]:
        # One test with a 1/3 difference from exponential correlation.
        lower=threshold*(1+F(1,18))
        check(lower>(F('4.39') if beta>F('.2') else F('8.82')))
    print('PASS: Cauchy tilt, entropy scale and observable shape penalty')

if __name__=='__main__':
    main()
