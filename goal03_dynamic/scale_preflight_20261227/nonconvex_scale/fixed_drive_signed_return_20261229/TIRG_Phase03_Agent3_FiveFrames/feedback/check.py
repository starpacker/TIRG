"""Exact algebra checks only. Does not use M1 trajectories."""
from fractions import Fraction as F
from itertools import product
from random import Random


def powers():
    # A pair (a,b) denotes R**a w**b, log factors left explicit.
    B = (F(1,4), F(1,2))
    d = (F(-1,2), F(1,2))
    l = tuple(-2*x for x in B)
    plus=lambda x,y:tuple(a+b for a,b in zip(x,y))
    mul=lambda x,a:tuple(t*a for t in x)
    zero=(0,0)
    assert plus(l,mul(B,2))==zero
    # Weighted radius costs from (9).
    diff = plus(mul(l,2),mul(B,2))
    assert plus(diff,mul(B,2))==zero
    rho=plus(d,B)
    assert rho==(F(-1,4),1)
    assert plus(diff,plus(mul(B,4),mul(d,2)))==mul(rho,2)
    # Endpoint, bilinear variation, trilinear variation.
    endpoint=plus(d,mul(l,F(-1,2)))
    Uvar=plus(plus(d,mul(l,F(1,2))),mul(B,2))
    Nvar=plus(plus(mul(d,2),mul(l,F(1,2))),mul(B,3))
    assert endpoint==Uvar==rho and Nvar==mul(rho,2)
    for a,b in [endpoint,Uvar,Nvar]:
        assert a+b*F(1,4)==0 and 3-6*b<=-3
    # route.md. Initial projection to rank R^2 has Lp norm
    # R^(-1/2-kappa/(8*C0)). Nonlinear error and Lyapunov trace follow.
    beta=F(1,4)
    nonlinear=-1+beta+F(1,8)
    trace=F(3,2)+F(3,2)*beta
    assert nonlinear==-F(5,8) and trace==F(15,8)
    assert 3-F(1,2)+nonlinear==trace<2
    print("coarse projection: nonlinear cost R^(-5/8+epsilon), Lyapunov trace R^(15/8)")
    for rank in (2,F(9,4)):
        assert rank/ F(2)-3 < -F(3,2)
    print('width and energy powers: endpoint = U = R^(-1/4) w, N = R^(-1/2) w^2')
    print('at w = R^(1/4) log^(-6), combined with log^3 the fees are log^(-3), log^(-9)')


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(M,x):
    return [dot(row,x) for row in M]


def sub(x,y):
    return [a-b for a,b in zip(x,y)]


def check_cells():
    # A toy law with a true refinement and nonuniform conditional probabilities.
    rng=Random(6325)
    for sweep in range(48):
        n=3
        cells=list(product(range(3),range(2),range(4)))
        p={i:rng.randrange(1,23) for i in cells}
        Z=sum(p.values())
        vals={i:[F(rng.randrange(-24,25),17) for _ in range(n)] for i in cells}
        A=[[rng.randrange(-6,7) for _ in range(n)] for _ in range(n)]
        M=[[F(A[i][j]+A[j][i],48) for j in range(n)] for i in range(n)]
        def av(ix,f):
            return sum(p[i]*f(i) for i in ix)/F(sum(p[i] for i in ix))
        def mean(ix):
            return [av(ix,lambda i:vals[i][j]) for j in range(n)]
        def Q(x):
            return dot(x,mv(M,x))
        def cov(ix,a,b):
            return av(ix,lambda i:a(i)*b(i))-av(ix,a)*av(ix,b)
        q=lambda i:vals[i][0]
        g=lambda i:vals[i][1]**2-vals[i][0]*vals[i][2]**2/6-vals[i][2]**3/18
        old=[[i for i in cells if i[0]==k] for k in range(3)]
        qbar=[av(ix,q) for ix in old]
        gbar=[av(ix,g) for ix in old]
        assert cov(cells,q,g)==cov(cells,lambda i:qbar[i[0]],lambda i:gbar[i[0]])+sum(
            sum(p[i] for i in ix)*cov(ix,q,g) for ix in old)/Z
        # Cubic score residual by exact Gram-Schmidt.
        W={i:q(i)-av(cells,q) for i in cells}
        P=[]
        for k in range(4):
            a={i:W[i]**k for i in cells}
            for u in P:
                c=av(cells,lambda i:a[i]*u[i])/av(cells,lambda i:u[i]**2)
                a={i:a[i]-c*u[i] for i in cells}
            P.append(a)
        assert all(av(cells,lambda i:a[i]*W[i]**j)==0 for j in range(3))
        abar=[av(ix,a.get) for ix in old]
        assert av(cells,lambda i:a[i]*g(i))==av(cells,lambda i:
            abar[i[0]]*gbar[i[0]]+(a[i]-abar[i[0]])*(g(i)-gbar[i[0]]))
        for ix in old:
            ms=mean(ix)
            Ts=av(ix,lambda i:Q(sub(vals[i],ms)))
            for k in range(2):
                iy=[i for i in ix if i[1]==k]
                m=mean(iy)
                T=av(iy,lambda i:Q(sub(vals[i],m)))
                d=sub(m,ms)
                delta=av(iy,lambda i:Q(vals[i]))-av(ix,lambda i:Q(vals[i]))
                joint=T-Ts+Q(d)
                assert delta==2*dot(ms,mv(M,d))+joint
                assert joint==av(iy,lambda i:Q(sub(vals[i],ms)))-Ts
    print('nested conditional law: 288 quadratic identities and 48 pairs of linear/cubic projections')


def abel():
    rng=Random(512)
    for degree in (2,3):
        for N in range(2,16):
            d=[[F(rng.randrange(-3,8),7) for _ in range(3)] for _ in range(N)]
            w=[F(3,4)**(N-i) for i in range(N)]
            a=[[F(rng.randrange(-8,9),13) for _ in range(3)] for _ in range(N)]
            # Quadratic or cubic powers of varying forms need not commute.
            val=lambda i,j:w[j]*dot(a[i],d[j])**degree
            prefix=lambda k,j:sum(val(i,j) for i in range(k))
            assert sum(val(j,j) for j in range(N)) == prefix(N,N-1)-sum(
                prefix(j+1,j+1)-prefix(j+1,j) for j in range(N-1))
    print('signed summation by parts: 28 varying matrix and tensor checks')


if __name__=='__main__':
    powers()
    check_cells()
    abel()
