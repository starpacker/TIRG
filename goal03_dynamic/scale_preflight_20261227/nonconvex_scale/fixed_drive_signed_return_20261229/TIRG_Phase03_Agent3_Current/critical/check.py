"""Deterministic algebra guards for gain.md, mixed.md and separated.md. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

from random import Random

rng = Random(20261229)

def dot(v, w):
    return sum(a*b for a,b in zip(v,w))

def mean(p, a):
    return dot(p, a)

def cov(p, a, b):
    return sum(w*x*y for w,x,y in zip(p,a,b))-mean(p,a)*mean(p,b)

def mv(A, x):
    return [dot(row, x) for row in A]

def bil(x, A, y):
    return dot(x, mv(A,y))

def sub(x, y):
    return [a-b for a,b in zip(x,y)]

def scal(a,x):
    return [a*b for b in x]

def vec(n):
    return [F(rng.randint(-30,30),7) for _ in range(n)]

def sym(n):
    a = [vec(n) for _ in range(n)]
    return [[(a[i][j]+a[j][i])/2 for j in range(n)] for i in range(n)]

def inv(x):
    return [v/sum(x) for v in x]

def shell_count(R,w):
    caps = [[] for _ in range(8)]
    for x in product(range(-R,R+1), repeat=3):
        if (R-w)**2<=dot(x,x)<=R**2:
            caps[sum(2**i for i,z in enumerate(x) if z<0)].append(x)
    highest=0
    for cap in caps:
        cnt=Counter((a+d,b+e,c+f) for a,b,c in cap for d,e,f in cap)
        assert all(dot(z,z)>=2*(R-w)**2 for z in cnt)
        highest=max(highest,max(cnt.values()))
    # For R>=4(w+2), unit cubes lie in shells of radii R-w-1 and R+1.
    # Their squared-radius interval has length <= 2R(w+2).
    # Restriction to the axial coordinate costs <= 2(w+2) in length.
    assert R>=4*(w+2)
    assert highest<=16*(w+2)**2*R
    return highest

def polynomial():
    # Verify the engineering normalization after shell cancellation.
    N=7
    R=9*N*N
    r=3*N
    X,Y,DX,DY=vec(4)
    for sign in (-1,1):
        gbar_num=F(sign,50)  # formal coefficient, independent of sqrt(3)
        def force(x,dx):
            return -F(R,18)*x**3+9*R**2*gbar_num*dx**2/r
        J=-F(R,6)*X**2*Y+18*R**2*gbar_num*DX*DY/r
        assert force(X+Y,DX+DY)-force(X,DX)-J==R**2*(-X*Y**2/(6*r*r)-Y**3/(18*R)+9*gbar_num*DY**2/r)

def dual():
    n=5
    d=[F(rng.randint(1,20),10) for _ in range(n)]
    T,M=sym(n),sym(n)
    I=list(product(range(n),repeat=2))
    lhs=sum(T[i][j]*M[i][j] for i,j in I)**2
    rhs=sum(d[i]*M[i][j]**2 for i,j in I)*sum(2*T[i][j]**2/(d[i]+d[j]) for i,j in I)
    assert lhs<=rhs

def cross():
    # One low innovation component. Random rational weighted finite support.
    n=4
    a=9
    p=inv([F(rng.randint(1,10),11) for _ in range(a)])
    Q=[F(rng.randint(1,10),11) for _ in range(a)]
    H=[vec(n) for _ in p]
    b=vec(a)
    qL=vec(a)
    M=sym(n)
    z=mean(p,Q)
    t=[w*x/z for w,x in zip(p,Q)]
    m=[mean(p,x) for x in zip(*H)]
    mt=[mean(t,x) for x in zip(*H)]
    y=[sub(x,m) for x in H]
    yt=[sub(x,mt) for x in H]
    d=sub(mt,m)
    G=[cov(p,x,b) for x in zip(*H)]
    GQ=cov(p,Q,b)+2*mean(p,qL)
    bt=[u+2*v/w for u,v,w in zip(b,qL,Q)]
    Gt=[cov(t,x,bt) for x in zip(*H)]
    K=[cov(p,x,Q) for x in zip(*H)]
    assert K==scal(z,d)
    R=[bil(x,M,x) for x in y]
    Rt=[bil(x,M,x) for x in yt]
    r=mean(p,R)
    rt=mean(t,Rt)
    assert cov(p,R,Q)==z*(rt-r+bil(d,M,d))
    def coef(x):
        return cov(p,[(u-mean(p,x))*(v-z) for u,v in zip(x,Q)],b)+2*cov(p,x,qL)
    HK=[coef(x) for x in zip(*H)]
    assert HK==[z*(g1-g0)+di*GQ for g1,g0,di in zip(Gt,G,d)]
    Hc=coef(R)-2*bil(G,M,K)
    A=cov(p,R,b)
    At=cov(t,Rt,bt)
    assert Hc==z*(At-A+2*bil(sub(Gt,G),M,d))+(rt-r+bil(d,M,d))*GQ
    raw=[bil(x,M,x) for x in H]
    assert cov(p,raw,b)==A+2*bil(m,M,G)
    assert coef(raw)==Hc+2*bil(m,M,HK)+2*bil(G,M,K)

if __name__=="__main__":
    # Complete square retains the chosen percentage and margin at zero thickness.
    assert F(8)-18**2*F(3,2500)*F(366,100)**2/(2*F(1,3)*F(99,100))>F(1,20)
    # Scaled cubic expansion uses r=sqrt(R).
    for R in [12,16,20]:
        print("R",R,"maximal same-octant pair count",shell_count(R,1))
    for _ in range(50):
        polynomial()
        dual()
        cross()
    print("PASS contraction margin and 50 exact nonlinear, trace-dual, tilted-gain checks")
