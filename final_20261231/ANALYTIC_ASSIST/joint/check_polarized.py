"""Signed tests for POLARIZED_ZH. Uses exact Gaussian moments, no trajectories."""
from fractions import Fraction as F
from math import prod
from moment_interval import bounds

def gaussian(n):
    return 0 if n%2 else prod(range(1,n,2))

def main():
    count=0
    for k in (F(-3),F(-1,4),F(0),F(2,3),F(5)):
        # Standard Gaussian, D=1. Lx=-x+k y, Ly=-y-k x.
        # Ground truth f=x, psi=(x+k y)/(1+k^2).
        a=1/(1+k*k)
        b=k*a
        d=[(1+a-k*b)/2,(b+k*a)/2]
        assert d==[a,b]
        for i in range(10):
            # H=x^(i+1)/(i+1), h=x^i
            ef=F(gaussian(i+2),i+1)
            ILH=-a*gaussian(i+2)+(k*b+i*a)*gaussian(i)
            assert (ef+ILH)/2==k*b*gaussian(i)
            assert (ef-ILH)/2==a*gaussian(i)
            # Independent test of a nonconstant current profile with a
            # manufactured source f=-L(x*y)=2xy+k(x^2-y^2) instead of q.
            # j_0=k*y, J(x)=k*x, psi=xy, E[partial_x psi|x]=0.
            ef=k*(gaussian(i+3)-gaussian(i+1))/(i+1)
            ILH=k*gaussian(i+1)
            assert (ef+ILH)/2==k*gaussian(i+1)
            assert ef-ILH==0
            count+=1
        # C=(1,-2); first q only, then the full linear span.
        for n in (1,2):
            G=[[int(i==j) for i in range(n)] for j in range(n)]
            neg,r2=bounds(G,d[:n],a,[[1,-2][:n]],[[5]],[1])
            assert (a-2*b+neg)**2<=r2
            if n==2:
                assert r2==0 and -neg==a-2*b
    print("PASS:",count,"polarized identities per source, manufactured current and nested Gram signs")
if __name__=='__main__':
    main()
