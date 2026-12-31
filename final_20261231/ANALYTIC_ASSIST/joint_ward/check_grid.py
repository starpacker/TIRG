"""A two-lag test that cannot be replaced by its diagonal."""
from fractions import Fraction as F

def main():
    g=F('1.0865')
    k=g/2
    a=1-k
    b=k/2
    d=F(3,4)-F(5,4)*k
    if min(a,d)<=0 or a*d>=b*b or a/4-b+d!=1-g:
        raise ArithmeticError('two-lag matrix')
    if (2-F('.0812'))**2*g<=4:
        raise ArithmeticError('current threshold')
    if F('.0105')*(2-2/g)<=F('.00166'):
        raise ArithmeticError('active threshold')
    print('PASS: both diagonals positive, joint obstruction and signed thresholds')
if __name__=='__main__':
    main()
