"""Rational verification of frequency-transfer and forecast constants."""
from fractions import Fraction as F

def check(ok):
    if not ok:
        raise ArithmeticError('forecast certificate')

def main():
    # Source splitting and storage identity, checked on exact coefficient vectors.
    for l,h in [(F('.6376671'),F('-.2111')),(F('.5031379'),F('-.1584'))]:
        d=h+l/2
        # Pairing-order: M', (|F|^2)', Re(F*xi)
        a=(l/4,-d/2,d-l/2)
        b=(l/4,-l/4-h/2,h)
        check(a==b)
    for B,pulse,j_half,j_exp,L in [(F('3.06'),F('.6732'),F('.149'),F('.214'),F('2.04')),
                                    (F('5.65'),F('.8230'),F('.242'),F('.289'),F('3.766'))]:
        check(1-1/B>pulse and 2*B/3>=L)
        check(B*(F(1,2)-j_half)**2>F(3,8))
        check(B*(F(1,2)-j_exp)**2>F(1,4))
    print('PASS: causal storage, half-lag and exponential forecast constants')

if __name__=='__main__':
    main()
