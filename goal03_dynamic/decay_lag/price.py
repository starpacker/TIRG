"""Uniform weighted terminal Y powers. Only rational arithmetic is used."""
from fractions import Fraction as F
from functools import cache
from math import comb,factorial,prod
assert __debug__
# n, A_n, b_n, coefficients in x=Y^2, z=.115 V from x^n to z^n
tests=[
(1,'30.41','0',['1','1']),
(1,'30.74','1',['1','1']),
(1,'32.49','2',['1','1']),
(3,'36','2',['1','2.4609996','3.9928014','.36035905']),
(3,'39.3','2.5',['1','2.55443','4.05883','.36398']),
(3,'43','3',['1','2.75818206','3.78595326','.36129934']),
(4,'38.5','2',['1','2.82858259','8.89874835','1.03248049','1']),
(4,'42.2','2.5',['1','3.02173924','9.34284381','1.14421864','1']),
(4,'46.9','3',['1','3.4057','8.38774','1.59771','1']),
(4,'49.4','3.25',['1','3.62328','7.72104','2.0297','1']),
(4,'51.8','3.5',['1','3.617','7.7412','2.0164','1'])]

@cache
def rules(n):
    ans=[]
    for m,r,b,_ in tests:
        if m==1:
            ans.append(tuple((F(r)+4*i,F(b)) for i in range(n)))
        if n==m and m>1:
            ans.append(tuple((F('32.49')+4*i,F(2)) for i in range(n-1))+((F(r),F(b)),))
    return ans

@cache
def coeff(rule,a,b):
    n=len(rule)
    D=n+8
    rates=[F()]+[j*x[1] for j,x in enumerate(rule,1)]
    assert max(rates)*b<1
    def column(i):
        c=comb(n,i)*prod(x[0] for x in rule[i:])/(F(n-i+1))
        p=[F()]*(D+1)
        for j in range(9):
            p[n-i+j]=c*sum((-x)**j for x in rates[i:])/factorial(j)
        # Bernstein controls on t=a+(b-a)u
        w=[sum(comb(j,k)*p[j]*a**(j-k) for j in range(k,D+1))*(b-a)**k for k in range(D+1)]
        return [sum(w[i]*comb(j,i)/comb(D,i) for i in range(j+1)) for j in range(D+1)]
    ans=list(zip(*(column(i) for i in range(n+1))))
    assert min(map(min,ans))>=0
    return tuple(ans)

@cache
def envelope(n,pay,lag,u_min):
    assert 0<=n<=4 and 0<=u_min<=lag<=4 and len(pay)==n+1 and min(pay)>=0
    if n==0:return pay[0]
    return min(max(sum(x*y for x,y in zip(row,pay)) for row in coeff(rule,F(u_min)/250,F(lag)/250))
               for rule in rules(n))

def Q(n,pay,lag,u_min=0):
    return envelope(n,tuple(map(F,pay[:n+1])),lag,u_min)
