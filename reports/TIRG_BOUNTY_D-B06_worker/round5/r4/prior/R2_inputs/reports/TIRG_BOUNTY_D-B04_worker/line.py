"""Sharp pair on one fixed line with its conjugate. Deterministic rational intervals."""
from fractions import Fraction as F
from math import isqrt
N=10**24
def lo(x): return F(isqrt(x*N*N),N)
def up(x): return lo(x)+F(1,N)
def length(v):return sum(i*i for i in v)
def add(x,y,s=1):return tuple(i+s*j for i,j in zip(x,y))
def K(l,rho):
    alpha=8
    Z=F('21.8')
    CF=1/(36*F('.053'))+F('.3888')/F('6.6')
    return (l+1/l)/2+rho*((1+1/l)*Z/(12*alpha)+CF/(2*alpha)*(F('25.99')/(l*alpha)+Z/2))
assert 1/K(F("1.48"),2)>F(".35")
g1=F('.519')
g2=F('.393')
assert 1/K(F('1.30'),1)>g1
assert 1/K(F('1.48'),1+1/lo(2))>g2
ap,am=F('.253'),F('.126')
assert g1-((1+lo(2))*g2-(up(2)-1))/2<ap
assert (1+up(2)-(lo(2)-1)*g2)/2-1<am
def overlap(x,q):
    return (up(length(add(x,q)))+up(length(add(x,q,-1)))-2*lo(length(q)))/2
def check(j,k):
    q=add(j,k)
    assert up(length(j))+2*up(length(q))<12
    h=length(add(j,k,-1))
    d=lo(length(j))-up(length(k))
    dp=(lo(h)+d)/2
    dm=(up(h)-d)/2
    op,om=overlap(k,q),overlap(j,q)
    bound=g1*dp-dm-ap*op-am*om
    print(j,k,'q',q,'lower x 1e6',bound*10**6//1)
    return bound
a,b,c,d=(1,0,0),(1,1,0),(1,2,0),(2,1,0)
for j,k in [(c,a),(d,a),(c,b),(d,b),(b,a)]:
    for s in [1,-1]:
        val=check(j,tuple(s*t for t in k))
        if k==a and j in [c,d]:assert val>0
assert check((2,2,0),b)>F('.733')
print('K upper',float(K(F('1.3'),1)),float(K(F('1.48'),1+1/lo(2))))
print('PASS signed lower on four c +/- a conjugate lines and internal 3b.')

