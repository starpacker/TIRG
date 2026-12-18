"""Short exact tests of the stopped shift and of the complex Hermite bound."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from sympy import symbols, I, Poly, conjugate, expand
def accepted():
    # Exact enumeration of a state-dependent moving probability, with measurable
    # amplitude and a genuine rejection branch. Kept as a small algebra test.
    T=5
    q=F(7,8)
    J={(F(1),F(2),0):F(1)}
    for i in range(T):
        H={}
        for (x,b,k),p0 in J.items():
            W=[x*b*q**(2*l) for l in range(T-i)]
            energy=sum(z*z for z in W)
            costs=0
            p=F(0)
            means=[F(0)]*(T-i-1)
            noisy=[F(0)]*(T-i-1)
            for xi in [-1,1]:
                a=F(2+int(x*xi>0),4)
                v=q*x-F(1,20)*x**3+F(1,5)*xi
                u=F(1+abs(xi),7)/(1+x*x)
                h=q*b+u
                z=[F(1,5)*xi*b*q**(2*l+1) for l in range(T-i-1)]
                rest=[q**(2*l)*((q*x+F(1,5)*xi)*u-F(1,20)*x**3*h) for l in range(T-i-1)]
                nextW=[v*h*q**(2*l) for l in range(T-i-1)]
                assert all(r+v0+e==w for r,v0,e,w in zip(W[1:],z,rest,nextW))
                assert W[0]**2+sum((w-v0-e)**2 for v0,e,w in zip(z,rest,nextW))==energy
                assert sum(w*w for w in W[:-1])<=energy
                p+=a/2
                for j,t in enumerate(z):
                    means[j]+=a*t/2
                    noisy[j]+=t*t/2
                for key,w in (((v,h,k+1),a),((x,b,k),1-a)):
                    H[key]=H.get(key,F(0))+w*p0/2
            assert all(2*m*m<=p*w for m,w in zip(means,noisy))
        assert sum(H.values())==1
        J=H
    print('exact accepted shift, independent selection disabled, accepted-mean inequality PASS')
def hermite():
    # Two real normals represented by one conjugate Fourier pair.
    x,y=symbols('x y',real=True)
    z=x+I*y
    def expected(poly):
        def m(j):return 0 if j%2 else F(factorial(j),factorial(j//2)*2**(j//2))
        return sum(c*m(i)*m(j) for (i,j),c in Poly(expand(poly),x,y).terms())
    # Wick chaos 3 of z^2 zbar: z zbar contraction is 2.
    for v in (z**3,z*z*conjugate(z)-4*z):
        n=expected(v*conjugate(v))
        d=expected((v*conjugate(v))**2)
        weights=(8,0) if v==z**3 else (F(16,9),F(8,9))
        assert n==6*sum(weights) and d<=108*sum(weights)**2+3240*sum(t*t for t in weights)
    print('complex real-field Wick normalization and fourth-moment bound PASS')
if __name__=='__main__':
    assert __debug__
    accepted();hermite()
