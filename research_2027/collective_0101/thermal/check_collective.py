"""Pure rational noncommuting-matrix and finite Gaussian-degree checks."""
from fractions import Fraction as F

def diag(a):
    return [[F(x) if i==j else F(0) for j in range(len(a))] for i,x in enumerate(a)]

def tr(a):
    return list(zip(*a))

def plus(a,b,c=F(1)):
    return [[x+c*y for x,y in zip(u,v)] for u,v in zip(a,b)]

def prod(a,b):
    return [[sum(x*y for x,y in zip(u,v)) for v in tr(b)] for u in a]

def times(a,c):
    return [[x*c for x in v] for v in a]

def eliminate(a):
    n=len(a)
    b=[list(u)+v for u,v in zip(a,diag([1]*n))]
    for j in range(n):
        d=b[j][j]
        assert d>0
        b[j]=[x/d for x in b[j]]
        for i in range(n):
            if i!=j:
                b[i]=[x-b[i][j]*y for x,y in zip(b[i],b[j])]
    return [r[n:] for r in b]

def block(a):
    return [u[:2] for u in a[:2]]

def posdef(a):
    assert a==[list(u) for u in tr(a)]
    eliminate(a)

def test(n,k,beta):
    # Generic SPD potential in a degree basis. The first two channels are constant.
    T=[[F((i*2+j*j+2*i*j+i*i+3)%11-5,5) for j in range(n)] for i in range(n)]
    B=plus(prod(tr(T),T),diag([F(i+1,19) for i in range(n)]))
    C=plus(B,diag([k-beta]*n))
    N=diag([i//2 for i in range(n)])
    J=diag([0,0]+[1]*(n-2))
    L0=plus(C,N,k)
    L=plus(L0,J,-k)
    assert prod(L0,J)!=prod(J,L0)
    A=times(block(eliminate(L)),k)
    A0=times(block(eliminate(C)),k)
    posdef(plus(A0,A,-1))
    # Resolvent iteration with signed feedback. The omitted tail is PSD.
    T0=eliminate(L0)
    P=times(prod(J,T0),k)
    r=k/(2*k-beta)
    Tj=T0
    S=diag([0,0])
    for j in range(6):
        S=plus(S,block(Tj),k)
        tail=plus(A,S,-1)
        posdef(tail)
        posdef(plus(diag([k/(k-beta)*r**(j+1)/(1-r)]*2),tail,-1))
        Tj=prod(Tj,P)
    # Exact constant-space Schur complement.
    Bll=[u[2:] for u in L[2:]]
    Blo=[u[:2] for u in L[2:]]
    Schur=plus(block(L),prod(prod(tr(Blo),eliminate(Bll)),Blo),-1)
    assert A==times(eliminate(Schur),k)

for n in (8,10,12):
    for beta in (F(5,32),F(117,500)):
        test(n,F(7,20),beta)

# Explicit h=1 and short-history obstruction. e^x <= 1/(1-x) for 0<=x<1.
b=F(117,500)
g=F(935,1000)
assert 1/(1-2*b)<1+g
assert (2*F(42,10)*F(1,10))/(1-2*b/10) < 6*F(5,32)
print("PASS: 6 noncommuting examples, 36 matrix remainder tests, 2 window guards")
