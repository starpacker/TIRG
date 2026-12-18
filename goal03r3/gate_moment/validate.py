"""Independent finite-law and Hermite polynomial calibrations."""
from fractions import Fraction as F
from math import comb, factorial
from moments import R, rr, iv, wick4

def finite():
    n=1024
    for a,b in [(F(1,10000),F(9,10000)),(0,F(55,100000)**2)]:
        mu=(3*a+b)/4
        C=(3*a*a+b*b)/4
        # Count the full adverse binomial tail without floating decisions.
        def fails(j):
            d=mu-(a*(n-j)+b*j)/n
            return d>0 and n*d*d>27*C
        bad=[j for j in range(n+1) if fails(j)]
        p=F(sum(comb(n,j)*3**(n-j) for j in bad),4**n)
        assert 0<rr(p)<iv.exp(-R('13.5'))
        print('finite Bernoulli count threshold and exact failure probability',max(bad),float(p))
    for t in range(401):
        for j in range(51):
            a=F(t,10**5);d=F(j,30);b=F('.0018');u=F('.00035')
            assert a*d<=u*d+b*d*d+max(0,a-u)**2/(4*b)
    print('posterior positive part identity checked')

def poly(x,y):
    z=[F(0)]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):z[i+j]+=a*b
    return z
def fourth(H):
    X=poly(H,H)
    Z=poly(X,X)
    return sum(v*F(factorial(j),2**(j//2)*factorial(j//2)) for j,v in enumerate(Z) if j%2==0)
def gaussian():
    # Y=(a G^2-b)^2, G standard normal. The 1D norms are attained exactly.
    for a,b,c in [(F(3),F(1),F(2)),(F(1,4),F(1,5),F(1,100))]:
        mean=3*a*a-2*a*b+b*b
        H=[b*b-c,0,-2*a*b,0,a*a]
        observed=fourth(H)
        exact={0:rr(mean-c),2:rr(6*a*a-2*a*b),4:rr(a*a)}
        bound=wick4(exact)
        assert rr(observed) in bound
        print('scalar Gaussian square exact positive coefficients',float(observed),bound)
    # Three independent modes with different real Fourier weights.
    Y=[F(7,9),F(-3,13),F(8,17)]
    b=F(3,5)
    raw=F(0)
    for i in range(9):
        for j in range(9-i):
            for k in range(9-i-j):
                l=8-i-j-k
                term=F(factorial(8),factorial(i)*factorial(j)*factorial(k)*factorial(l))*(-b)**l
                for a,n in zip(Y,[i,j,k]):
                    term*=a**n*F(factorial(2*n),2**n*factorial(n))
                raw+=term
    d=sum(Y)-b
    mu=d*d+2*sum(a*a for a in Y)
    H=sum((8*a*a+4*a*d)**2 for a in Y)/2
    U=24*sum(a**4 for a in Y)+16*sum(a*a*c*c for j,a in enumerate(Y) for c in Y[:j])
    bound=wick4({0:rr(mu),2:iv.sqrt(rr(H)/2),4:iv.sqrt(rr(U)/24)})
    assert rr(raw)<bound
    print('three-mode Gaussian exact and Hermite upper',float(raw),bound.b)
if __name__=='__main__':finite();gaussian()
