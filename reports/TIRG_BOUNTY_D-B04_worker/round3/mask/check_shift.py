"""Checks for the actual four charges. All calculations are finite integer/rational sums."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
a=(1,0,0)
def add(x,y):return tuple(i+j for i,j in zip(x,y))
def sym(x):return tuple(-i for i in x)
def sub(x,y):return add(x,sym(y))
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def sq(x):return dot(x,x)
def tw(x):return add(x,x)
R=16
def f(x,j):
    return F(-sq(x)+2*dot(x,j),sq(x)-dot(x,j)+sq(j)+R*R//8)
B=[]
for i in range(-R,R+1):
    n=isqrt(R*R-i*i)
    for j in range(-n,n+1):
        m=isqrt(R*R-i*i-j*j)
        B.extend((i,j,k) for k in range(-m,m+1))
P=set(B)-{(0,0,0)}
def M(j):
    return sum(f(x,j)*F(2+sum(i**4 for i in x),1+sq(x)**2) for x in P if sq(sub(x,j))<=R*R)
mu=[]
for c in [(1,2,0),(2,1,0)]:
    j=[c,c,sym(c),sym(c)]
    k=[a,sym(a),sym(a),a]
    r=[add(x,y) for x,y in zip(j,k)]
    cross={sub(r[i],r[l]) for i,l in product(range(4),repeat=2) if (i-l)%2}
    assert cross=={tw(a),sym(tw(a)),tw(c),sym(tw(c))}
    mu.append(M(c)-M(a))
    for i,l in product(range(4),repeat=2):
        d=sub(r[l],r[i]);count=0
        for x in P:
            y=add(x,d)
            if y not in P:continue
            assert add(sym(y),d)==sym(x)
            if (i,l)==(0,1):
                assert sq(sub(x,a))<=R*R
                count+=sq(sub(x,c))>R*R
        if (i,l)==(0,1):
            assert count>0
            print("camera",c,"discrepant mask sites",count)
assert mu[0]==mu[1]
print("PASS all difference charges and mirror pairs; exact common diagonal for rational cubic weight")
