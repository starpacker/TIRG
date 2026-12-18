"""Exact checks of the random-sign law and score sensitivity in LIMIT.md."""
from fractions import Fraction as F
from itertools import product
def check(n,m):
    L=F(4);e=F(1,4*(n+2));p=2*e/L
    def f(theta):
        measure=F();inc=F();z=F();v=F()
        for s,t in product((-1,1),repeat=2):
            # for either fixed nuisance sign the functional must be identical
            rows=[(n*p,L,s), (1-(n+1)*p,0,0)]
            for h in (-1,1):
                rows.append((p*(1+h*s*t*m*theta)/2,2*L,h))
            assert sum(w for w,r,h in rows)==1
            def price(cap):
                a=sum(w*min(cap,r) for w,r,h in rows)
                b=sum(w*h*min(cap,r) for w,r,h in rows)
                return a,b,a*(b/a)**n
            a,b,k=price(L)
            A,B,K=price(2*L)
            measure+=A/8;inc+=(A-a)/8;z+=(K-k)/8;v+=B/8
        assert v==0 and measure+(1-(n+2)*e)==1 and inc==e
        return z
    # Derivative of a polynomial of degree <= n by exact interpolation at 0.
    t=F(19,20)
    dx=F(1,100*n)
    rows=[f(t+j*dx) for j in range(n+1)]
    d=F()
    for j in range(1,n+1):
        rows=[b-a for a,b in zip(rows,rows[1:])]
        d+=(-1)**(j-1)*rows[0]/j
    assert d/dx>=n*e/4
    return d/dx
def info(t,h):
    # Joint information in k labels sharing one unknown fair sign.
    def score(seq):
        total=F();dt=F()
        for sig in (-1,1):
            p=F(1,2);u=F()
            for h in seq:
                p*=(1+h*sig*t)/2
                u+=h*sig/(1+h*sig*t)
            total+=p;dt+=p*u
        return dt*dt/total
    x=sum(score(seq) for seq in product((-1,1),repeat=h))
    if h==1:assert x==0
    assert x<=2*(h-1)/(1-t*t)
if __name__=='__main__':
    assert __debug__
    for n in range(2,14,2):assert check(n,1)==check(n,-1)
    for t in (F(1,10),F(3,4),F(19,20)):
        for h in range(1,8):info(t,h)
    print('Exact cap sensitivities for n=2,4,...,12 and both fixed signs passed.')
    print('21 exact sign mixtures: zero first-hit information and repeated-hit upper passed.')
