"""Exact algebra test on a finite nonreversible semigroup and a kernel obstruction."""
from fractions import Fraction as F
from math import factorial as fac
from pathlib import Path
import json

assert __debug__
here=Path(__file__).resolve().parent
W=((6,-4,1),(-4,1,0),(1,0,0))
def dot(a,b):return sum(x*y for x,y in zip(a,b))/len(a)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(s,v):return tuple(s*x for x in v)
def sub(a,b):return plus(a,scale(-1,b))
def mul(a,b):return tuple(x*y for x,y in zip(a,b))
def test(bias):
    # Finite cyclic chain, uniform invariant law. No trajectory sampling.
    def P(v,n=1,sign=1):
        t=F(1,3)+sign*bias
        u=F(1,3)-sign*bias
        for _ in range(n):
            v=tuple(t*x+u*y+z/3 for x,y,z in zip(v[1:]+v[:1],v[-1:]+v[:-1],v))
        return v
    def v(f):return scale(F(1,2),sub(P(f),P(f,1,-1)))
    a,d,c=[tuple(map(F,t)) for t in [(1,2,-3,0,4),(2,0,1,-1,3),(-2,4,3,-4,0)]]
    f=[a,d,mul(a,d),mul(d,d)]
    R=[F(5,6),F(2,3),F(5,9),F(4,9)]
    direct=drift=move=VD=DD=F()
    for i,j,g,w in [(0,1,mul(c,d),3),(0,3,c,1),(2,1,c,1)]:
        for i0,j0,k in [(i,j,w),(j,i,-w)]:
            x,y=R[i0],R[j0]
            A,B=f[i0],f[j0]
            M=mul(g,B)
            D=sub(P(A),scale(x,A))
            J=sub(P(B),scale(y,B))
            for u in range(1,4):
                for b in range(1,4):
                    q=F(k*W[u-1][b-1],3*u*b)
                    if not q:continue
                    direct-=q*dot(sub(P(A,u,-1),A),mul(g,sub(P(B,b),B)))/2
                    for t in range(u):
                        z=q*x**(u-1-t)
                        drift-=z*(1-y**b)*dot(v(A),P(M,t))
                        for r in range(t):
                            move+=z*(1-y**b)*dot(P(D,r),v(P(M,t-1-r)))
                        for s in range(b):
                            l=z*y**(b-1-s)
                            VD+=l*dot(P(v(A),t,-1),mul(g,P(J,s)))
                            M2=mul(g,scale(F(1,2),plus(P(J,s),P(J,s,-1))))
                            for r in range(t):
                                DD+=l*dot(v(P(D,t-1-r)),P(M2,r))
    assert direct==drift+move+VD+DD
    if bias:assert all((direct,drift,move,VD,DD))
    return list(map(str,(direct,drift,move,VD,DD)))

def obstruction():
    # Lower bound on the separate VD product as a temporal multiplier,
    # NOT a model for the physical invariant law. Rotate by pi in one frame.
    # At frequency (-pi,+pi), both endpoint numerators are real.
    def atan(q,n):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    def pi(n,m):return 16*atan(5,n)-4*atan(239,m)
    assert F('3.14159265')<pi(12,13)<pi(13,12)<F('3.14159266')
    l,u=F('3.14159265'),F('3.14159266')
    def exp(x):
        assert 0<x<1
        z=sum((-x)**j/fac(j) for j in range(20))
        return z,z+x**20/fac(20)
    def response(x,y,i,j):
        real=F()
        for r in range(1,4):
            for s in range(1,4):
                a=(-1)**(r*i)
                b=(-1)**(s*j)
                real+=min(F(W[r-1][s-1],r*s)*(a-z)*(b-w)
                          for z in exp(r*x) for w in exp(s*y))
        # Re 1/((x-i*i*pi)(y+i*j*pi)) is positive, including the two
        # cases in which the numerator can be negative.
        if real>=0:
            return real*(x*y+i*j*l*l)/((x*x+i*i*u*u)*(y*y+j*j*u*u))
        return real*(x*y+i*j*u*u)/((x*x+i*i*l*l)*(y*y+j*j*l*l))
    x=F('11.974')/250
    y=F('20.974')/250
    A=response(x,y,1,1)
    B=response(x+y,y,2,1)
    C=response(x,2*y,1,2)
    # X_d=0.1 e^iθ, X_c=0.1 e^-3iθ, v_a=0.1 e^iθ,
    # D_d=0.4 e^iθ. All other labelled factors vanish.
    # The three surviving coefficient weights are 1,1/3,2/3.
    value=(A+B/3+2*C/3)/2500
    assert A>F('2.613') and value>F('.001')
    # Optional labelled moment constraints used on C_VD. The two
    # nonzero fields have modulus .1 and T=0 in this relaxation.
    import curve
    for (k,i),tab in curve.A.items():
        if k in ('J','R','T'):continue
        if k=='U':x=F(i==0,10)
        if k=='X':x=F(i in (1,2),10)
        if k=='D':x=F(2*(i==1),5)
        if k=='pair':x=F(i==0,100)
        if k=='joint':x=F(i in ('dc','dd'),25)
        assert min(tab.values())>=x
    return dict(omega='pi',multiplier_low=[str((z*10**12//1)) for z in (A,B,C)],
                signed_VD_low=str(value*10**12//1),unit='1e-12')

if __name__=='__main__':
    a=test(F(1,5))
    b=test(F(-1,5))
    assert F(a[0])==-F(b[0])
    assert test(F())==['0']*5
    print(json.dumps(dict(direct_and_four_terms=a,reversed=b,abstract=obstruction()),indent=1))
