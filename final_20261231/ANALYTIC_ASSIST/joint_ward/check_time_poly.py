"""Rational time-Gram matrix operations for backward generator residuals.

No stochastic or physical integration. Arguments are coefficient arrays of
polynomials in t, or of L^2(mu)-valued polynomials supporting scalar arithmetic.
Use Fraction for scalar arguments; Gram entries should be upper-bounded as a
single linear functional of moments, not replaced by unsigned terms.
"""
from fractions import Fraction as F
from math import factorial

def time_gram(n,sigma=F(1),scale=F(1)):
    """(i,j) -> integral of exp(-2 sigma t) t^(i+j) scale(1+t/scale)^2."""
    sigma,scale=map(F,(sigma,scale))
    if min(sigma,scale)<=0 or n<1:
        raise ValueError("positive scale, decay and coefficient count required")
    g=[F(factorial(i))/(2*sigma)**(i+1) for i in range(2*n+1)]
    return [[scale*g[i+j]+2*g[i+j+1]+g[i+j+2]/scale
             for j in range(n)] for i in range(n)]

def derivative(p,sigma=F(1)):
    """Coefficient array of the differentiated exponential-polynomial."""
    if not p:
        raise ValueError("nonempty coefficient array required")
    return [(i+1)*p[i+1]-sigma*p[i] if i+1<len(p) else -sigma*p[i]
            for i in range(len(p))]

def residual(p,lp,sigma=F(1)):
    """lp[j] is the supplied exact polynomial L p[j]."""
    return [x-y for x,y in zip(derivative(p,sigma),lp,strict=True)]

def weighted_gram_value(moment_matrix,sigma=F(1),scale=F(1)):
    n=len(moment_matrix)
    if any(len(row)!=n for row in moment_matrix):
        raise ValueError("square residual moment matrix required")
    k=time_gram(n,sigma,scale)
    return sum(k[i][j]*moment_matrix[i][j] for i in range(n) for j in range(n))

def response_laplace(c,z,sigma=F(1)):
    """Exact for rational z with positive real part, real arithmetic only."""
    z,sigma=F(z),F(sigma)
    if z<=0 or sigma<=0:
        raise ValueError("positive discount and trial decay required")
    return sum(x*factorial(i)/(z+sigma)**(i+1) for i,x in enumerate(c))

def check(t):
    if not t:
        raise ArithmeticError("time polynomial identity")

def main():
    for s,a in [(F(1),F(1)),(F(3,2),F(5,4)),(F(1,10),F(100))]:
        p=[F(2),F(3,7),F(-1,2),F(1,13)]
        lp=[-7*x for x in p]  # formal eigenvector only
        r=residual(p,lp,s)
        check(derivative(r,s)==residual(derivative(p,s),derivative(lp,s),s))
        for z in (F(1,2),F(2)):
            check(response_laplace(r,z,s)==
                  (z+7)*response_laplace(p,z,s)-p[0])
        mat=[[x*y for y in r] for x in r]
        g=weighted_gram_value(mat,s,a)
        h=[a*r[0]]+[a*y+x for x,y in zip(r,r[1:])]+[r[-1]]
        direct=sum(x*y*factorial(i+j)/(2*s)**(i+j+1)
                   for i,x in enumerate(h) for j,y in enumerate(h))/a
        check(g==direct and g>=response_laplace(r,s,s)**2)
    print("PASS: time Gram, transform and second backward residual")

if __name__=='__main__':
    main()
