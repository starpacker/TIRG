"""Uniform finite-order lift of the camera-only example. No MH assertion."""
from verify import F,test
from math import prod
L=512
def weights(n,m):
    # Solve the interpolation problem for nodes (a L^i)^2 in units of a^2.
    t=[L**(2*i) for i in range(m+1)]
    b=[F(1)]
    for i in range(1,m+1):
        lag=prod(F(1-t[j],t[i]-t[j]) for j in range(1,m+1) if i!=j)
        assert abs(lag)<=2
        b.append(-F(lag)/t[i]**n)
    z=sum(map(abs,b))
    for k in range(m):
        assert sum(x*u**(n+k) for x,u in zip(b,t))==0
    for j in (0,2,2*n-1):
        assert sum(abs(x)*L**(j*i) for i,x in enumerate(b))/z<=F('1.004')
    print('n, number of new atoms, matched degree, controlled absolute radial moment',
          n,m,2*n+2*m-1,2*n-1)
def bound(n):
    assert n in (28,90)
    # Product (1-L^{-2d}) >= 1-sum L^{-2d} >= 1-1/(L^2-1).
    assert 1-F(1,L**2-1)>F(1,2)
    assert 2*F(1,L-1)<F('.004')
    assert 2*F(1,L**(2*n)-1)<F('1e-100')
def main():
    assert __debug__
    for n,a in ((90,F(2)),(28,F('.8'))):
        bound(n)
        for m in (0,1,3,11,33):weights(n,m)
        test(n,a,extra=F('1e-100'))
if __name__=='__main__':main()
