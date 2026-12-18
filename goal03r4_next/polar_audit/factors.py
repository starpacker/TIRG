"""Exact finite checks for changes of law, signed moments and batch constants."""
from fractions import Fraction as F
from itertools import product
import sympy as sp
def gaussian():
    p,s,x,d,t=sp.symbols('p s x d theta',positive=True,real=True)
    h=1+(p+1)*s
    ell=-x*x/2 + p*(-x*x/2+(x+d)**2/(2*(1+s))+2*x*t-t*t)
    y=sp.solve(sp.diff(ell,x),x)[0]
    claim=p*((2*p-1)*t*t+((p+1)*d*d+4*p*d*t-4*p*p*s*t*t)/(2*h))
    assert sp.simplify(ell+h*(x-y)**2/(2*(1+s))-claim)==0
    z,a=sp.symbols('z a',positive=True)
    assert sp.simplify(((p+1)*z*z+4*p*z*a-4*p*p*s*a*a)/h-z*z/s+(z-2*p*s*a)**2/(s*h))==0
    print('Gaussian square complete and penalty coefficient exact')
def finite():
    # These are unnormalized direction weights, with an extra zero-target row.
    rows=[(F(1,8),F(3,8),F(2,3),F(1,7)),(F(3,8),F(1,8),F(1,3),F(6,7)),(F(1,2),F(1,2),F(0),F(0))]
    a=b=F(0)
    for v,w,p,q in rows:
        lhs=(p+q)**2/(2*(v+w))
        rhs=(p*p/v+q*q/w)/2
        assert rhs-lhs==(w*p-v*q)**2/(2*v*w*(v+w))
        a+=lhs;b+=rhs
    print('mixed M, matched M, looser M',a,b,2*b)
    cases=0
    for L in map(F,[1,2,4,8]):
        for pairs in ([(F(0),F(1)),(F(3,4),F(-1)),(F(15,4),F(1,3)),(F(13),F(-2,3))],
                      [(F(2),F(0)),(F(11),F(-3,4))]):
            M=F(len(pairs))
            A=sum(min(L,r) for r,h in pairs)/M
            A1=sum(min(2*L,r) for r,h in pairs)/M
            x=sum(min(L,r)*h for r,h in pairs)/(M*A)
            y=sum(min(2*L,r)*h for r,h in pairs)/(M*A1)
            p=A/A1
            z=(y-p*x)/(1-p) if p<1 else F(0)
            for n in range(2,9):
                cost=n+F(n,2)*(A1-A)/A*(1-(1-p)**(n-1))
                assert cost<=n*(F(3,2)-F(1,2**n))
                s=t=F(0)
                for flags in product([0,1],repeat=n):
                    k=sum(flags)
                    r=p**(n-k)*(1-p)**k
                    g=F(2)*L*(x**(n-k)*z**k-(1-F(k,n))*x**n)
                    s+=r*g*A1/(2*L)
                    envelope=F(2)*L*(2-F(1,n)) if k else F(0)
                    t+=r*envelope**2*A1/(2*L)
                assert s==A1*y**n-A*x**n and t<=2*L*(A1-A)*n*(2-F(1,n))**2
                cases+=1
    print('shared replacement probabilities, work and moment bound',cases)
def tails():
    for n in (4,12,20,80):
        c={j:F(2,j-1) for j in range(2,n,2)}
        c[n]=F(124)
        assert sum((2*j-1)*q for j,q in c.items())<=260*n
        S=sum(sum(q*(2-F(1,j)) for j,q in c.items() if j>=i)**2 for i in range(1,n+1))
        assert S<253**2*n
    for m in range(1,12):
        for r in (F(0),F(1),F(17,3),F(9),F(65537,2)):
            y=min(r,F(2**m))
            j=sum(2**i*(min(r,F(2**(i+1)))-min(r,F(2**i))) for i in range(m))
            assert 2*j<=y*y
    print('base-to-last-cap factor, transfer and variance checks complete')
if __name__=='__main__':
    assert __debug__
    gaussian();finite();tails()
