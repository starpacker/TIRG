"""Exact support of a partially specified response Gram matrix.

Use integer or rational-string inputs; no empirical or rounded moments are certified.
Q = E[(Lp)(Lp)^t], v = E[(Lp)(q-Eq)], c = Var(q),
U_ij = E[B_i.grad p_j], D_ij = V P_* E[B_i.B_j].
"""
from fractions import Fraction as F

def rational(x):
    if isinstance(x, bool) or not isinstance(x, (F, int, str)):
        raise TypeError("provide exact integers, Fractions or rational strings")
    return F(x)

def dot(x,y):
    if len(x)!=len(y):
        raise ValueError("dot product shape mismatch")
    return sum((a*b for a,b in zip(x,y)),F(0))

def gram_solve(Q, rhs):
    """One symmetric elimination, allowing redundant zero pivots. RHS as columns."""
    n=len(Q)
    if any(len(row)!=n for row in Q) or any(len(b)!=n for b in rhs):
        raise ValueError("matrix shape mismatch")
    A=[list(map(rational,row)) for row in Q]
    if any(a!=b for row,col in zip(A,zip(*A)) for a,b in zip(row,col)):
        raise ValueError("Gram must be symmetric")
    rhs=[list(map(rational,b)) for b in rhs]
    for i in range(n):
        pivot=A[i][i]
        if pivot<0:
            raise ValueError("negative pivot")
        if pivot==0:
            if any(A[i][j] for j in range(i,n)):
                raise ValueError("nonzero cross term on a zero diagonal")
            if any(b[i] for b in rhs):
                raise ValueError("right side outside range")
            continue
        for j in range(i+1,n):
            if not A[j][i]:
                continue
            factor=A[j][i]/pivot
            for k in range(i,n):
                A[j][k]-=factor*A[i][k]
            for b in rhs:
                b[j]-=factor*b[i]
    for b in rhs:
        for i in range(n-1,-1,-1):
            b[i]=((b[i]-dot(A[i][i+1:],b[i+1:]))/A[i][i] if A[i][i] else F(0))
    return rhs

def bounds(Q, v, c, U, D, weights):
    """Return centre and squared radius of the requested linear combination."""
    if len(U)!=len(weights) or len(D)!=len(U) or any(len(row)!=len(U) for row in D):
        raise ValueError("channel shape mismatch")
    U=[list(map(rational,row)) for row in U]
    v=list(map(rational,v))
    weights=list(map(rational,weights))
    z,*sol=gram_solve(Q,[v]+U)
    residual=rational(c)-dot(v,z)
    if residual<0:
        raise ValueError("impossible observable variance")
    C=[[rational(y)-dot(u,w) for y,w in zip(row,sol)] for row,u in zip(D,U)]
    gram_solve(C,[])
    center=-dot(weights,[dot(u,z) for u in U])
    radius2=residual*dot(weights,[dot(row,weights) for row in C])
    return center,radius2

def sign(center,radius2):
    center,radius2=map(rational,(center,radius2))
    if radius2<0:
        raise ValueError("negative squared radius")
    if center**2<=radius2:
        return "UNRESOLVED"
    return "POSITIVE" if center>0 else "NEGATIVE"
