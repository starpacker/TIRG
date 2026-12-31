"""Algebra and deterministic threshold checks for BOOTSTRAP_ZH.md."""
from fractions import Fraction as Q
from itertools import product

for p in range(1, 101):
    k=2*p-2
    d=Q(1,k+2)
    T=-2+d
    L=1-d
    low=max(-T,T,T+4*L)
    high=T-k*L
    assert 0<L<1 and low<=2-d
    assert high-2<=-(2*p+1)
    assert high-1<=-2*p
    assert Q(p)-Q(1,2)-p<0
    m=1
    while m**3<=2*p:
        m+=1
    for R in (2*m,3*m-1,7*m+1):
        grid=m*(R//m)
        assert grid**3*8>=R**3
        assert 3*grid**2<4*R**2
    a,b,c=Q(p,p+2),Q(1,p+2),Q(1,p+2)
    assert a+b+c==1 and a-p*b==0 and 2*a+4*c==2
    assert 1/(a+c)-1==Q(1,p+1)
    window=2-Q(1,p+2)
    assert window/2<1 and window*(p+2)>=2*p
    assert 1-Q(1,p+2)*(p+1)==Q(1,p+2)
print("PASS: induction exponents, grid, holder, windows and final bound p=1..100")

# The terminal event estimate remains pathwise even at extreme amplitudes.
for x,y,u in product(range(-24,25),range(-24,25),range(1,15)):
    assert x**4*(abs(x)>u)<=16*((x-y)**4+y**4*(2*abs(y)>u))
    assert abs(x+y)*(abs(x+y)>u)<=2*(abs(x)*(2*abs(x)>u)+abs(y)*(2*abs(y)>u))
print("PASS: deterministic tail splitting finite checks")
