"""All-center bound, using the integer Fourier quartic bound from out/proof.md."""
from fractions import Fraction as F
from mpmath import iv
from itertools import product
iv.dps=42
R=iv.mpf
def bound():
    assert 45<(44*R(6)/100)**4
    assert iv.log(1/R('.000065'))<R('9.65')
    assert iv.log(12)<R('2.5') and iv.exp(R('.54'))<R('1.72')
    assert R('1.1')*R('1.0001')**122<R('1.114')
    assert R(12)*R('25.5')+R('.13')*R('26.5')**2+R('.125')<400
    assert 4096*iv.exp(-24)<iv.exp(-15)
    worst=R(0)
    for j in range(3000):
        t=R(j)/500
        v=R(j+1)/500
        e=(R('7.94')*v**3+15)**2/4000
        w=iv.exp(R('.3')*v*v-t**4/24)
        d,r=R('9.65'),R('1.114')
        val=8*R('1.72')+w*(400+16*(9*(e+r*d)+R('1.7')*(e*e+r*(2*e+d)*d)))
        worst=max(worst,val.b)
    # beyond 6, each power at most 12 multiplied by exp(.3t²-t⁴/24) is decreasing
    assert R(12)+R('.6')*36-6**4/R(6)<0
    assert worst<11600
    Z=R('1.273')
    for p in product(range(-3,4),repeat=3):
        k=9*sum(x*x for x in p)
        if k<=81:Z*=iv.sqrt((k+R('1.6'))/(k+2))
    print('max integrand upper',worst,'Z lower',Z)
    return Z.a
if __name__=='__main__':bound()
