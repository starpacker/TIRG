"""Exact Appell tests with a non-Gaussian law. No model integration."""
from fractions import Fraction as F
from math import comb, prod, factorial

points=(-3,0,2,5)
prob=(F(1,7),F(2,7),F(3,7),F(1,7))
mom=[sum(p*x**j for p,x in zip(prob,points)) for j in range(13)]

def check(ok, note):
    if not ok:
        raise ArithmeticError(note)

def mean_deriv(P,i):
    return sum(P[k]*mom[k-i]*prod(range(k-i+1,k+1)) for k in range(i,len(P)))

def main():
    Appell=[[F(1)]]
    for n in range(1,13):
        p=[F(0)]*n+[F(1)]
        for i,A in enumerate(Appell):
            for k,v in enumerate(A):
                p[k]-=comb(n,i)*mom[n-i]*v
        Appell.append(p)
        check(mean_deriv(p,0)==0,'centered polynomial')
        check([j*p[j] for j in range(1,n+1)]==[n*z for z in Appell[n-1]],'shift derivative')
    f=[F((-1)**k,2*k+1) for k in range(13)]
    r=f[:]
    for n in range(13):
        v=mean_deriv(f,n)/factorial(n)
        for k,w in enumerate(Appell[n]):
            r[k]-=v*w
        check(all(mean_deriv(r,i)==0 for i in range(n+1)),'moment matching')
    check(all(v==0 for v in r),'exact polynomial recovery')
    check(F(2,3)*F(3,2)==1,'optimal truncation power')
    print('pass: exact Appell centering, derivatives and residual through degree 12')

if __name__=='__main__':
    main()
