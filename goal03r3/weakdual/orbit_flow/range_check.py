"""All-center envelope for the signed Young difference and normalizer."""
from mpmath import iv
from itertools import product
iv.dps=45
R=iv.mpf
def bounds():
    assert (1-R('.008'))**(-16)<R('1.138')
    assert (R('2.6'))**4>45
    assert R('.433')*(1+R('2.6')**3)<R('8.05')
    assert iv.log(12)<R('2.5')
    k=R('.09')
    M=2*k+k*k/2
    initial=12*M+R('.13')*M*(M+53)
    worst=R(0)
    for j in range(3000):
        low,up=R(j)/500,R(j+1)/500
        weight=iv.exp(R('.3')*up**2-low**4/24)
        c=R('.00375')*(15+R('8.05')*up**3)
        J=R('1.138')*k*(c+2*(R('.028125')-R('.008')))+k*k*((1-R('.008'))**(-32)-1)/32
        value=weight*(initial+16*(9*J+55*J**2))
        worst=max(worst,value.b)
    assert R('.6')*36-6**4/R(6)+6<0
    Z=R('1.313')
    for p in product(range(-3,4),repeat=3):
        K=9*sum(x*x for x in p)
        if K<=81:Z*=iv.sqrt((K+R('1.6'))/(K+2))
    print('uniform |T|, normalizer upper',worst,Z.b,flush=True)
    return worst,Z.b
if __name__=='__main__':bounds()

