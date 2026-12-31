"""Exact lower roots and stationary rotating OU normalization in LAG_CURRENT_ZH."""
from fractions import Fraction as F
from math import isqrt

def main():
    for B,row in [(F('4.16'),[1549,9160,32270,91888,308469]),
                  (F('8.36'),[4027,14143,40685,104956,330388])]:
        for x,n in zip(map(F,['.5','1','2','4','10']),row):
            # Outward upper rounding of 1/sqrt(Bx).
            scale=10**12
            y=B*x
            upper=F(isqrt(scale**2*y.denominator//y.numerator)+1,scale)
            assert upper**2*y>1
            C=(1-upper)/2
            m=F(n,100000)
            assert 0<C<F(1,2) and m< F(1,2)+x*C
            assert x*C*C+(m-x*C)**2>m
    # L X1=-X1+k X2; L X2=-X2-k X1, covariance I, D=1.
    for n in range(13):
        k=F(n,3)
        for j in range(1,21):
            x=F(j,7)
            a=1+x
            det=a*a+k*k
            r=a/det
            d=1-x*r
            c=k*k/det
            J=a*c
            assert c==d-r and x*r*r<=d*(1-d)
            assert J-x*c==c
            assert J-x*c*c-(J-x*c)**2==(1+x)*(k*a/det)**2
            assert (c*(1+x)-J)**2<=J*(1+x-J)/x
    print("PASS: 10 necessary lower bounds and 260 exact directed current tests")

if __name__=='__main__':
    main()
