"""Independent rational expansion of moving-center covariation and the 2+1 flattening."""
from check import F, dot, mv, bil, scal, vec, sub, sym, inv, mean, cov, product, rng


def verify(n):
    M=sym(n)
    samples=[vec(n) for _ in range(8)]
    obs=vec(8)
    p=inv([F(rng.randrange(1,20)) for _ in obs])
    dp=[z*(b-mean(p,obs)) for z,b in zip(p,obs)]
    G=[dot(dp,u) for u in zip(*samples)]
    m=[dot(p,u) for u in zip(*samples)]
    y=[sub(s,m) for s in samples]
    q=[bil(u,M,u) for u in y]
    a=mean(p,q)
    h=[bil(u,M,G) for u in y]
    # V(p+t dp) has degree <=4 since Var(q-2t h) removes constants.
    def loss(t):
        pt=[b+t*d for b,d in zip(p,dp)]
        r=[bil(sub(u,scal(t,G)),M,sub(u,scal(t,G))) for u in y]
        return cov(pt,r,r)
    coeff=(-loss(2)+16*loss(1)-30*loss(0)+16*loss(-1)-loss(-2))/24
    # dI/sqrt(2) gives an extra factor 1/2.
    term=2*mean(p,[v*v for v in h])-2*dot(dp,[(r-a)*v for r,v in zip(q,h)])-dot(dp,q)**2/2
    assert coeff/2==term
    v=vec(n)
    third=sum(v[i]*M[j][k]*dot(dp,[u[i]*u[j]*u[k] for u in y])
              for i,j,k in product(range(n),repeat=3))
    assert third==dot(dp,[dot(u,v)*r for u,r in zip(y,q)])
    # Check the 2+1 contraction without a Frobenius penalty.
    z=vec(n)
    b=[v[i]*dot(M[j],z) for i,j in product(range(n),repeat=2)]
    assert dot(b,b)==dot(v,v)*dot(mv(M,z),mv(M,z))


for n in range(1,6):
    for _ in range(6):
        verify(n)
print("PASS 30 rational mean-shift brackets and 2+1 contractions")
