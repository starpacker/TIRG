"""Check the quotient and the entropy transfer arithmetic in TILT_ZH."""
from fractions import Fraction as F

def main():
    for r in map(F,['.07','.1','1','2','12']):
        for a in (-3,1,4):
            for x in (-7,2,6):
                for y in (-4,1,7):
                    # Scalar component, rho=r, partial rho=a, v=x, partial v=y
                    left=y*y/r-2*x*y*a/r**2+x*x*a*a/r**3
                    right=r*(y/r-x*a/r**2)**2
                    assert left==right
    for M in (F('.5'),F(2),F(9)):
        for i in range(11):
            b=i*M/10
            theta=1/(4*M+2*b)
            assert theta>=1/(6*M)
            assert -2/(4*M+2*b)**2 + 2*theta**2==0
    print("PASS: quotient squares and dimension-free stopped martingale exponent")

if __name__ == '__main__':
    main()
