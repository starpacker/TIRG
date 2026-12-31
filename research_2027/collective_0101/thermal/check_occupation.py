"""Exact checks of the delayed-gradient matrix reduction. No field simulation."""
from fractions import Fraction as F
from itertools import product


def M(a, b, c, d):
    return ((F(a), F(b)), (F(c), F(d)))


def plus(*args):
    return tuple(tuple(sum(x[i][j] for x in args) for j in range(2)) for i in range(2))


def times(k, x):
    return tuple(tuple(k * a for a in r) for r in x)


def tr(x):
    return tuple(zip(*x))


def mult(x, *args):
    for y in args:
        x = tuple(tuple(sum(a*b for a,b in zip(r,c)) for c in tr(y)) for r in x)
    return x


def det(x):
    return x[0][0]*x[1][1] - x[0][1]*x[1][0]


def inv(x):
    (a,b),(c,d) = x
    assert det(x) > 0
    return times(1/det(x), M(d,-b,-c,a))


def sym(x):
    return times(F(1,2), plus(x,tr(x)))


def quad(x, a, y):
    return sum(x[i]*a[i][j]*y[j] for i in range(2) for j in range(2))


def apply(x, y):
    return tuple(sum(a*b for a,b in zip(r,y)) for r in x)


def test(j):
    I=M(1,0,0,1)
    k=F(3,8)
    z=F(1,20)
    # C=(k-z)I-sym(J), including a nonzero skew part.
    Js=[M(-1,j,-j-1,-3), M(-2,j+2,-j, -2), M(-2,-2,1,-1)]
    Cs=[plus(times(k-z,I), times(-1,sym(J))) for J in Js]
    probs=[F(1,5), F(3,10), F(1,2)]
    def mean(xs):
        return plus(*(times(p,x) for p,x in zip(probs,xs)))
    A=mean([inv(C) for C in Cs])
    R=mean([mult(J,inv(C)) for J,C in zip(Js,Cs)])
    S=mean([mult(J,inv(C),tr(J)) for J,C in zip(Js,Cs)])
    Y=times(F(1,7),M(3,j,j,10))
    assert mult(Y,R)!=mult(R,Y)
    D=plus(Y,times(-F(1,2),R))
    cost=plus(mult(D,inv(A),tr(D)),times(-F(1,4),S))
    res=plus(S,times(-1,mult(R,inv(A),tr(R))))
    assert res[0][0]>0 and det(res)>0
    assert cost==plus(mult(Y,inv(A),Y),times(-1,sym(mult(R,inv(A),Y))),times(-F(1,4),res))
    T=inv(Y)
    dY=M(j,1,1,0)
    LY=M(0,-1,-1,j)
    dT=times(-1,mult(T,dY,T))
    LT=plus(times(-1,mult(T,LY,T)),times(2,mult(T,dY,T,dY,T)))
    assert plus(times(F(1,2),LT),times(-1,mult(dT,Y,dT)))==times(-F(1,2),mult(T,LY,T))
    for v in product(range(-2,3),repeat=2):
        # Each F_i is a different vector, E F_i=Y v.
        ys=[apply(mult(inv(C),plus(mult(inv(A),tr(D)),times(F(1,2),tr(J)))),v)
            for J,C in zip(Js,Cs)]
        assert tuple(sum(p*y[t] for p,y in zip(probs,ys)) for t in range(2))==apply(Y,v)
        assert sum(p*(quad(y,C,y)-quad(v,J,y)) for p,C,J,y in zip(probs,Cs,Js,ys))==quad(v,cost,v)


for j in range(1,5):
    test(j)

# Two-state three-date stopping calculation, direct enumeration versus the recursion.
P=M(F(3,4),F(1,4),F(1,3),F(2,3))
g=[(F(3,4),F(2,3)),(F(1,4),F(8,9)),(F(1,7),F(4,5))]
values=g[-1]
for now in reversed(g[:-1]):
    values=tuple(map(min,now,apply(P,values)))
for i in range(2):
    strategies=[g[0][i]]
    for stop in product([True,False],repeat=2):
        strategies.append(sum(P[i][j]*(g[1][j] if stop[j] else apply(P,g[2])[j]) for j in range(2)))
    assert values[i]==min(strategies)
print('PASS: 100 constrained minimizers, 4 noncommuting products and 2 stopping checks')
