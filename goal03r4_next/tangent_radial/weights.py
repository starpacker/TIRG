"""Exact shell moments for nonconstant part of the clipped force before clipping."""
from collections import Counter
from itertools import product,combinations_with_replacement
from math import lcm,factorial
from fractions import Fraction as F
from functools import lru_cache
S=[u for u in product(range(-3,4),repeat=3) if 0<sum(t*t for t in u)<=9]
n=len(S)
K=[9*sum(t*t for t in u) for u in S]
Q=[q+1 for q in K]
H=F(1,1000)
def rad(q):return H*q*q*((1-H*q)**2-1)/2
A=list(map(rad,Q))
def variance(w):
    I={v:j for j,v in enumerate(S)}
    M=lambda i,j:I.get(tuple(x+y for x,y in zip(i,j)),-1)
    J=[[M(i,j) for i in S] for j in S]
    b=[5*k+8 for k in K]
    d=lcm(*b)
    r=[5*d//k for k in b]
    L=lcm(*(x.denominator for x in w))
    u=[int(x*L) for x in w]
    W=[[u[j] if j>=0 else 0 for j in row] for row in J]
    c=[[-9*sum(x*y for x,y in zip(i,j)) for i in S] for j in S]
    a=[sum(W[i][j]*c[i][j]**2*r[j] for j in range(n))*r[i] for i in range(n)]
    e=F(2*sum(a),L*d*d)
    v2=F(32*sum(z*z for z in a),(L*d*d)**2)
    v4=0
    for i,j,k in combinations_with_replacement(range(n),3):
        l=I.get(tuple(-x-y-z for x,y,z in zip(S[i],S[j],S[k])),-1)
        if l<k:continue
        assert W[i][j]==W[k][l] and W[i][k]==W[j][l] and W[i][l]==W[j][k]
        m=24
        for z in Counter((i,j,k,l)).values():m//=factorial(z)
        f=W[i][j]*c[i][j]*c[k][l]+W[i][k]*c[i][k]*c[j][l]+W[i][l]*c[i][l]*c[j][k]
        v4+=m*f*f*r[i]*r[j]*r[k]*r[l]
    v4=F(24*v4,9*L**2*d**4)
    fac=F(1,5000000)
    return e*fac,(v2+v4)*fac**2
def moments():
    for name,w in [('unit',[F(1)]*n),('q',[F(q,82)**2 for q in Q]),('rad',[q*q for q in A])]:
        m,v=variance(w)
        print(name,'Gaussian mean, sd, Gibbs sd around Gaussian mean',float(m),float(v)**.5,float(v*F('2.74'))**.5)
if __name__=='__main__':
    assert __debug__
    moments()
