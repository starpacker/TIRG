"""Rational projection. The weights cancel all one-site terms identically."""
from calibration import *
from pathlib import Path
from fractions import Fraction as F
from math import prod
root=Path(__file__).resolve().parent
D0=100000
D1=50*D0**4
def damp(S):
    return 3*D0**4 + 47*prod(D0-(267+900*int(b)) if j else D0 for b,j in zip(k,S))
def row(t):
    sets=[tuple(u>j for u in t) for j in range(4)]
    a=[damp(S)**4 for S in sets]
    b=[damp([not i for i in S])**4 for S in sets]
    out=[prod(a)]+[0]*48
    for j,S in enumerate(sets):
        code=6*S[0]+3*S[1]+S[2]+S[3]
        out[1+12*j+code]=prod(b[:j])*prod(a[j+1:])
    return list(map(int,out))
def integer_rows():
    return list(map(list,zip(*([a-b for a,b in zip(row(t),row(u))] for t,u in zip(idx.tolist(),both[186:].tolist())))))
def solve(A):
    # Fraction-free elimination.
    n=len(A)
    d=1
    for j in range(n):
        u=next(i for i in range(j,n) if A[i][j])
        A[u],A[j]=A[j],A[u]
        v=A[j][j]
        for i in range(j+1,n):
            w=A[i][j]
            for l in range(j+1,n+1):
                a,r=divmod(v*A[i][l]-w*A[j][l],d)
                assert not r
                A[i][l]=a
        d=v
    z=[F(0)]*n
    for j in range(n-1,-1,-1):
        z[j]=(F(A[j][n])-sum(A[j][i]*z[i] for i in range(j+1,n)))/A[j][j]
    return z
def total(a,b):
    return sum(x*y for x,y in zip(a,b))
def weights(seed='weights.txt'):
    raw=[int(x) for x in (root/seed).read_text().split()]
    assert len(raw)==186
    rows=integer_rows()
    Y=np.array([[x/(D1**(16 if i==0 else 12)) for x in a] for i,a in enumerate(rows)])
    assert abs(Y-operator(.94,True).T).max()<2e-14
    # Pivot indices are frozen after the first run. QR only proposed a basis.
    piv=root/'pivots.txt'
    I,J=map(lambda s:list(map(int,s.split())),piv.read_text().splitlines())
    assert len(I)==len(J)==22
    X=solve([[rows[i][j] for j in J]+[-total(rows[i],raw)] for i in I])
    w=list(map(F,raw))
    for j,x in zip(J,X):w[j]+=x
    assert all(total(a,w)==0 for a in rows)
    dist=sum(map(abs,X))/10**10
    assert dist<F(2,10**9)
    print('rank at least 22, exact rows',len(rows),'L1 seed adjustment',float(dist))
    return [x/10**10 for x in w]
if __name__=='__main__':
    w=weights()
    print('max weight',float(max(map(abs,w))))
