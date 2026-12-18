"""Five-frame finite orbit and independent Bessel calibration on the hidden subgroup."""
from fractions import Fraction as F
from itertools import product
from mpmath import mp
mp.dps=53
def finite(marked):
    n=3
    states=list(product(range(n),repeat=2))
    def K(x,i,y,j):
        if not marked:
            return F(1,n*n+3)+(F(3,n*n+3) if (x,i)==(y,j) else 0)
        # Three visible states, translated hidden angle mod 3, inhomogeneous killing.
        atom=(11+x if x==y and i==j else 0)
        value=1+(7 if (y-x)%3==1 else 0)+((j-i+x+2*y)%3)
        return F(atom+value,64)
    Q=[[sum(K(x,0,y,j) for j in range(n)) for y in range(n)] for x in range(n)]
    for x,i in states:
        for y in range(n):assert sum(K(x,i,y,j) for j in range(n))==Q[x][y]
        if marked:assert sum(Q[x])<1
    def power(f):
        a=sum(f,F(0))
        assert a>0
        return a
    total=F(0);dist=F(0)
    for word in product(range(n),repeat=5):
        f=[F(1,n*n)]*n
        m=F(1,n)
        for x,y in zip(word,word[1:]):
            f=[power(f[i]*K(x,i,y,j) for i in range(n)) for j in range(n)]
            m*=Q[x][y]
        assert sum(f)==m
        rev=F(1,n)
        for x,y in zip(word,word[1:]):rev*=Q[y][x]
        total+=m;dist+=abs(m-rev)
    if marked:assert total<1 and dist>0
    else:assert total==1 and dist==0
    print('marked, movies, mass, L1 direction',marked,n**5,total,dist)
def gaussian():
    # Two-dimensional Gaussian angular likelihoods with exact conditional Bessel mean.
    I=lambda x:mp.besseli(0,x)
    x=mp.mpf('3.25')
    a,b=mp.mpf('.33'),mp.mpf('.19')
    direct=mp.quad(lambda t:mp.exp(x*mp.cos(t)+a*mp.sin(t)+b*mp.cos(t)),[-mp.pi,mp.pi])/(2*mp.pi)
    exact=I(mp.sqrt((x+b)**2+a*a))
    assert abs(direct-exact)<mp.mpf('1e-48')
    # Opposite angular shifts give a strict conditional Hellinger loss.
    loss=I(mp.sqrt(x*x+a*a))/I(x)-1
    assert loss>0
    print('Gaussian integral, Bessel discrepancy, strict gap',direct,abs(direct-exact),loss)
def phase():
    # An invisible nuisance angle must leave all visible scores unchanged.
    # dP ∝ 1+rho sin(k phi); theta independent. 2N-point exact DFT.
    # The same property applies to any two movie laws, including the fiber witnesses.
    for k in (181,383):
        N=2*k+2
        p=[mp.sin(2*mp.pi*k*j/N)/5 for j in range(N)]
        assert abs(mp.fsum(p)/N)<mp.mpf('1e-48')
        norm=mp.fsum(q*q for q in p)/N
        assert abs(norm-mp.mpf('.02'))<mp.mpf('1e-48')
        for d in range(1,9):
            assert abs(mp.fsum(p[j]*mp.cos(2*mp.pi*d*j/N) for j in range(N)))<mp.mpf('1e-45')
        print('visible hidden harmonic retained',k,norm)
if __name__=='__main__':
    assert __debug__
    finite(False);finite(True);gaussian();phase()
