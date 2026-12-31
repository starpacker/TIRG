"""Rational checks of the tensor recurrence in TENSOR_ZH.md."""
from fractions import Fraction as Q

def check(ok, note):
    if not ok:
        raise ArithmeticError(note)

def main():
    a2, drive, g, beta, n = Q('.0972'), Q('.312'), Q('.85'), Q('.234'), 5
    check(drive**2>a2 and 6*a2/Q('.10')<9,'metric')
    check((1-4*Q('.15'))/6==Q(1,15) and Q('.05')/6==Q(1,120),'weighted costs')
    check(2*Q(n,9)<2 and 8*a2*n/g<5 and n*n/(9*g)<4,'contractions')
    # (1/18 - a^2/72) EQ <= .234 sqrt(EQ) + 5. At 300 this fails.
    check((Q(1,18)-a2/72)*300 > beta*18+5,'quartic bound')
    check(Q('9.234') + Q(18,6)+2*drive*Q('4.25') < 16,'directional derivative')
    check(beta+1+Q(16**2,3)<100 and beta+16<100,'initial step')
    check(2*15+5<6**2 and beta+3+Q(1,3)<4,'j^1.5 majorant')
    check(100*2/g<300 and 1/g+12000<20000,'metric removal')
    # Compare squares of growth exponents for the two source terms:
    # j^(3/2), j^2 / j^(p/2), j^3 / j^p must not exceed j^p.
    p=Q(3,2)
    check(max(Q(3,2), 2-p/2, 3-p)==p,'factorial power')
    check(1/(1-p/2)==4,'entire order upper bound')
    print('pass: tensor HS square factorial exponent',p,'Taylor denominator',1-p/2)

if __name__=='__main__':
    main()
