"""Shifted four-lag skew filter, rational intervals and Bernstein positivity."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod, factorial, comb
class I:
    def __init__(self,x,y=None):
        self.l,self.h=(x.l,x.h) if isinstance(x,I) else (Q(x),Q(x if y is None else y))
        assert self.l<=self.h
    def __add__(self,b):
        b=I(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):return self+-I(b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        b=I(b)
        v=[a*c for a in (self.l,self.h) for c in (b.l,b.h)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=I(b)
        assert b.l*b.h>0
        return self*I(1/b.h,1/b.l)
    def size(self):return max(abs(self.l),abs(self.h))
    def grid(self,D=10**10):return (self.l*D//1,-(-self.h*D//1))
def det(A):
    return sum((-1)**sum(x>y for i,x in enumerate(p)for y in p[i+1:])*prod(row[j] for row,j in zip(A,p)) for p in permutations(range(4)))
def hyp(x,k):
    assert 0<=x<=2
    b=sum(x**j/factorial(j) for j in range(k,50,2))
    return I(b,b+2*x**50/factorial(50))
def weights(z):
    n=range(1,5)
    c=[hyp(j*z,0)for j in n]
    s=[hyp(j*z,1)for j in n]
    a=[[u-1 for u in c],s,[j*u for j,u in zip(n,c)],[j*u for j,u in zip(n,s)]]
    b=[I(z*z),I(0),I(0),I(2*z)]
    d=det(a)
    return [det([[b[i] if j==k else a[i][j] for j in range(4)] for i in range(4)])/d for k in range(4)]
def bern(w,z,l):
    # x in [l,l+1]. Retain m=0,...,8. Exact power-to-Bernstein conversion.
    M=9
    D=2*M+2
    p=[I(0)]*(D+1)
    err=0
    for j in range(l+1,5):
        L=j-l
        for m in range(M):
            n=2*m+4
            a=w[j-1]*Q(m+1,factorial(n))*z**(2*m)
            for k in range(n+1):p[k]+=a*comb(n,k)*L**(n-k)*(-1)**k
        err+=w[j-1].size()*2*(M+1)*z**(2*M)*L**(2*M+4)/factorial(2*M+4)
    return min(sum(p[k].l*Q(comb(i,k),comb(D,k)) for k in range(i+1)) for i in range(D+1))-err
def check(z):
    w=weights(z)
    assert w[3].l>0 and sum(w).l > -4
    b=min(bern(w,z,l)for l in [1,2])
    assert b>0
    mass=sum(n*u for n,u in enumerate(w,1))/z**4
    assert mass.l>0
    print('omega',250*z,'w*1e10',[u.grid()for u in w])
    print('mass*1e10',mass.grid(),'middle lower*1e6',b*10**6//1,'sum abs upper*1e6',-(-sum(u.size()for u in w)*10**6//1))
    return mass.h, sum(u.size() for u in w)
if __name__=="__main__":
    for v in [30, 50, 70, 100]:
        mass,row=check(Q(v,250))

        assert mass<Q(837,1000) and row<26
        if v==50:
            assert mass<Q(835,1000) and row<Q(24133,1000)
            h=Q(1,250)
            assert h*h*(Q(1999,1000)-2*h**3*mass*18000000)/row>Q(49,10**9)
