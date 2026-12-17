"""Deterministic fourth-chaos contractions for a passive hidden-orientation test."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from mpmath import iv
iv.dps=40
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
def coords():
    q0=F("2.67010586735269")
    K={i:9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9}
    c={i:1/(q0+v) for i,v in K.items()}
    sign={i:int(v==45) for i,v in K.items()}
    assert len(c)==123 and sum(sign.values())==24
    return q0,c,sign
def add(i,j):return tuple(a+b for a,b in zip(i,j))
def moments():
    q0,c,s=coords()
    # Common integer scale avoids large rational sums in the contractions.
    from math import lcm
    d=lcm(*(v.denominator for v in c.values()))
    U={i:int(d*v) for i,v in c.items()}
    B,C=[(Counter(),Counter()) for _ in range(2)]
    for i,x in U.items():
        for j,y in U.items():
            k=add(i,j)
            e=s[i]^s[j]
            B[e][k]+=x*y
            C[e][k]+=x*x*y
    keys=set(B[0]).union(B[1])
    assert all(sum(a*a for a in k)<=36 for k in keys)
    T=2*sum(B[0][k]*B[1][k] for k in keys)
    v=F(T,24*d**4)
    s2=F(sum(C[0][k]*B[1][k]+C[1][k]*B[0][k] for k in keys),3*d**5)
    v4=F(sum((B[0][k]+B[1][k])**2 for k in keys),24*d**4)
    cross=F(sum(B[0][k]*B[1][k]*(B[0][k]+B[1][k]) for k in keys),8*d**6)
    lam=[x*sum(y*B[1^s[i]^s[j]][add(i,j)] for j,y in U.items()) for i,x in U.items()]
    assert sum(lam)==T
    r1=F(sum(x*x for x in lam),T*T)
    r2=F(2*sum((B[0][k]*B[1][k])**2 for k in keys),T*T)
    kurt=3+96*r1+108*r2+432*min(r1,r2)
    L=sum(c.values())
    rem=q0-1-L/2
    bound=3*(q0-1)**2/2-(q0-1)*L/2+L*L/8
    var=rem**2*sum(v*v for v in c.values())/2+v4
    cost=(rem*s2/2-cross)/v
    return v,cost,rem,bound,var,kurt,r1,r2
def report():
    vals=moments()
    print('V, weighted log, remainder, cap, variance, kurtosis, r1, r2')
    print(*map(float,vals))
    V,J,d,M,var,K,r1,r2=map(rr,vals)
    Z=1+(iv.exp(M)-1-M)/M**2*var
    best=V*iv.exp(J)/Z
    print('Z norm upper, simple response lower',Z.b,best.a)
    print('b, max absolute test, passive response lower')
    for b in (R(1)/3,R('.5'),R(1),R(2),R(3),R(5)):
        m=iv.sqrt(1/(2*iv.e*b))
        response=best*iv.exp(-b*K*V)
        print(float(b.b),m.b,response.a)
if __name__=='__main__':report()
