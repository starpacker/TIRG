"""Rational primal and dual bounds using all marginals of the same 99,874 triples."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import ast

def tv(p,q):
    return sum(abs(a-b) for a,b in zip(p,q))/2

def pair(p,i,j):
    result=[F(0)]*4
    for k,v in enumerate(p):
        bits=format(k,'03b')
        result[int(bits[i]+bits[j],2)]+=v
    return result

def table(n,p,m):
    return [n-p-m,m,m,p-m]

def brackets(x):
    scale=10**22
    a=isqrt(x.numerator*scale**2//x.denominator)
    lower=F(a,scale)
    upper=F(a+1,scale)
    assert lower**2<=x<upper**2
    return lower,upper

def run():
    lines=Path('motor_audit.txt').read_text().splitlines()
    data=ast.literal_eval(next(s for s in lines if s.startswith('T chronological words ')).split('words ')[1])
    w=[F(data[format(k,'03b')]) for k in range(8)]
    n=sum(w)
    assert n==99874
    marg=[pair(w,i,j) for i,j in ((0,1),(1,2),(0,2))]
    print('empirical ordered pairs',[[int(x) for x in row] for row in marg])
    l=F(7,3)
    p=41834-l
    m1=14250+l
    m2=F(39363,2)
    q=[table(n,p,m) for m in [m1,m1,m2]]
    lower=F(14,3)
    # TV_01 >= mass on the event 01 lost, TV_12 >= gain on unequal pairs.
    assert (2*marg[0][1]-marg[1][1]-marg[1][2])/3==lower
    assert max(tv(a,b) for a,b in zip(marg,q))==lower
    r,s=[1-m*n/(p*(n-p)) for m in (m1,m2)]
    assert 0<r<1 and r*r<s<r
    print('pair minimax',lower/n,float(lower/n),'r1,r2',float(r),float(s))
    # Columns 111, 010, 101, 000, and off-diagonal means
    A,D,B,E,C,H=w[7],w[2],w[5],w[0],(w[3]+w[6])/2,w[1]
    assert w[1]==w[4]
    drift=D+C-H-B
    u=C+3*A/4
    lo,hi=brackets(u*u-C*C+A*(D-drift/2))
    t=2*(u-lo) # slightly above the exact positive root
    X=C-t/2
    Z=D+3*t/4-drift/2
    Y=B+t/4+drift/2
    feasible=[E,H,Z,X,H,Y,X,A]
    assert min(feasible)>0 and sum(feasible)==n and X+Z==Y+H
    assert A*Z>=X**2 and E*Y>=H**2 and tv(w,feasible)==t
    rho=X/A
    # Linear separating functional evaluated on empirical and feasible tables
    weight=[0,F(-1,4),F(-1,2),rho+F(1,4),F(-1,4),F(-1,2),rho+F(1,4),-rho**2]
    span=max(weight)-min(weight)
    assert span==rho+F(3,4)
    score=lambda w: sum(v*g for v,g in zip(w,weight))
    lower3=score(w)/span
    assert score(feasible)<=0 and 0<=t-lower3<F(1,10**16)
    assert F(79397350872,10**12)<lower3/n<t/n<F(79397350873,10**12)
    print('triple TV',float(lower3/n),float(t/n),'rho',float(rho))
    print('ratio',float(lower3/lower))
    print('PASS: rational lower and upper certificates')

if __name__=='__main__':run()
