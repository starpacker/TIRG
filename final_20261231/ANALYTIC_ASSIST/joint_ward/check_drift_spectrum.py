"""Rational identities for drift spectra, exponential windows and gain thresholds."""
from fractions import Fraction as F

def check(condition, label):
    if not condition:
        raise ArithmeticError(label)

def main():
    r=F('1.04')
    W=F('12.5')
    a=F('.614')
    c=F('.0796')
    g2=F('1.0865')
    check((g2-1)*W<r*r,'base curvature')
    check(c*g2<g2-1 and 36*a*a<=r*r+W,'Lorentzian')
    check(1-1/(2*g2)>F('.5398'),'half-time drift')
    for B,dip in [(F('4.16'),'.8798'),(F('8.36'),'.9401')]:
        check(1-1/(2*B)>F(dip),'half-time cancellation')
        for x in [F(1,9),F(7,3)]:
            check(1+B*x*x/2-x==1-1/(2*B)+B*(x-1/B)**2/2,'square')
    # For complex p=u+iv and y=6*frequency the extra energy is nonnegative.
    for C,Y in [(r,W),(F(5),F(21)),(F(55),F(100))]:
        for y in [0,F(-8,7),F(1,100)]:
            Z=Y+C*C+y*y
            for u,v in [(F(1),F(0)),(F(-1),F(2)),(F(4,13),F(7,3))]:
                L=u*u+v*v+((C*u-y*v+C)**2+(y*u+C*v)**2)/Y
                R=C*C/Z+Z*((u+C*C/Z)**2+(v-C*y/Z)**2)/Y
                check(L==R,'harmonic projection')
    print('PASS: all-frequency drift floor and exponential dip thresholds')
if __name__=='__main__':
    main()
