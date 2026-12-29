"""Outward rational four-lag Peano threshold, no dynamical model fit."""
from fractions import Fraction as Q
from math import factorial

h=Q(1,250)
m=Q(9749,10000)
# Cardinal derivative formulas for nodes 0,h,...,4h.
d1=[Q(t,12) for t in (-25,48,-36,16,-3)]
d2=[Q(t,12) for t in (35,-104,114,-56,11)]
for n in range(5):
    assert sum(j**n*v for j,v in enumerate(d1)) == (n==1)
    assert sum(j**n*v for j,v in enumerate(d2)) == 2*(n==2)
# On x in [i,i+1] check Bernstein coefficients at degree four for
# K_2 = sum d2_j (j-x)_+^4/24 and -K_1; the common factor 1/24 is removed.
for d in (d2,[-t for t in d1]):
    for i in range(4):
        bern=[sum(d[j]*(j-i)**(4-k)*(j-i-1)**k for j in range(i+1,5)) for k in range(5)]
        assert min(bern)>=0
def ex(x):
    assert 0<=x<=2
    t=Q(1)
    p=t
    for i in range(1,41):
        t=t*x/i;p+=t
    return p,p+2*t*x/41
def limits(omega):
    r=h*omega
    weights=[a-2*r*b for a,b in zip(d2,d1)]
    if r==0:
        C=sum(z*i**5 for i,z in enumerate(weights))/120
        assert C==Q(5,6)
    else:
        # nonnegative kernel integrated against exp(r*x).
        C=(sum(max(w*e for e in ex(r*j)) for j,w in enumerate(weights))+r*r)/r**5
    L=sum(abs(w)*ex(r*j)[1] for j,w in enumerate(weights) if j)
    return C,L
print('omega | kernel upper (1e-6 units) | threshold lower | L1 upper (1e-6 units)')
for omega in (0,30,40,50,60,75,90,100,125):
    C,L=limits(omega)
    print(omega, -(-C*10**6//1),m//(h**3*C),-(-L*10**6//1),sep=' | ')
assert m//(h**3*limits(0)[0])>18_200_000

# B''(lambda)/2 multiplier, polynomial identity in u=exp((omega-lambda)h)
# and affine in r. Test both coefficients in r at five distinct rational u.
for r in [Q(0),Q(1)]:
    a=4*(r+Q(25,12))
    weights=[c-2*r*d for c,d in zip(d2,d1)]
    for u in [Q(k,4) for k in range(6)]:
        x=1-u
        assert 1-sum(w*j*j*u**j/2 for j,w in enumerate(weights)) == x**3*(a-(a-1)*x)
r=Q(1,5)
a=4*(r+Q(25,12))
x0=3*a/(4*(a-1))
assert 0<x0<1 and x0**3*(a-(a-1)*x0)<Q(3,2)
for radius,bound in [(r,Q(3,2)),(Q(2,25),Q(6,1000))]:
    z=ex(radius)[1]-1
    assert z**3*(a+(a-1)*z)<bound

# Formula (7) after factoring exp(-omega*t), with test monomials t^k.
# h=1 and modified exponential factors have been absorbed.
from math import comb
for r in [Q(0),Q(1,5),Q(1,2)]:
    a=4*(r+Q(25,12))
    w=[c-2*r*d for c,d in zip(d2,d1)]
    for j in (0,1,2):
        m0=2-j
        for k in range(16):
            n=j+k
            lhs=(2*(n==2)-2*r*(n==1)-sum(wi*i**n for i,wi in enumerate(w)))/factorial(j)
            if k<m0:rhs=0
            else:
                d=k-m0
                diff=lambda p:sum((-1)**i*comb(p,i)*i**d for i in range(p+1))
                beta=[2*Q(1,(d+1)*(d+2)),2*Q(1,d+1),Q(1)][j]
                rhs=beta*factorial(k)/factorial(d)*(a*diff(3)-(a-1)*diff(4))
            assert lhs==rhs
print("PASS multiplier, global and central caps, and coupled-shift identities")
