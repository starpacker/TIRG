"""Thresholds and finite-difference identities for a limiting covariance."""
from fractions import Fraction as F
from math import factorial

def check(ok, name):
    if not ok:
        raise ArithmeticError(name)

def main():
    for B,a,b in [('1.0865','.0406','.7243'),('4.16','.509','2.773'),('8.36','.654','5.573')]:
        check(F(B)*(1-F(a))**2>1,'linear cusp')
        check(2*F(B)>3*F(b),'quadratic cusp')
    # Example covariance (1+t+t^2/3) exp(-t).
    for n,want in enumerate([1,0,-F(1,6),0,F(1,24)]):
        check(sum(c*F((-1)**(n-j),factorial(n-j)) for j,c in enumerate([1,1,F(1,3)]) if j<=n)==want,'example')
    # Bilateral Fourier transform: 2 Re[1/z+1/z^2+2/(3z^3)].
    for y in (F(0),F(5,11),F(-9,7)):
        t=1+y*y
        check(2*(1/t+(1-y*y)/t**2+F(2,3)*(1-3*y*y)/t**3)==F(16,3)/t**3,'spectrum')
    print('PASS: linear and quadratic cusp thresholds and finite-entropy example')
if __name__=='__main__':
    main()
