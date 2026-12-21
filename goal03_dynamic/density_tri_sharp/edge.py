"""Physical B, stationary boundary conditioning of disjoint and adjacent edges."""
from pathlib import Path
folder=Path(__file__).resolve().parent
import sys
sys.path.insert(0,str(folder.parent/'density_tri_variance'))
from upper import *
TA=F(load('density_hodge_product/checked')['Q'])
P4=root(F(load('density_hodge_second/checked')['P']['L4'])**2/2)
Dminus=root(F(load('density_history_filter/joint')['B']['norm4sq'][1])/2)
P2=root(supported({(1,1,1):F(1)}))
def bounded(X):return root(sum(v**2 for v in X))
def rung(H,t,p=4):
    _,nu,integ=prices(t)
    a,b=polys(H,nu)
    d=[x*z for x,z in zip(integ,D4 if p==2 else D8)]
    M=[root(y**p*fac(p),2*p)for y in nu]
    Ff=fieldL[2*p]
    err=[]
    for i in legs:
        j,k=(i+1)%3,(i+2)%3
        Li=H[i]
        err.append(Li[j,]*d[j]*Ff[k]+Li[k,]*d[k]*Ff[j]+Li[tuple(sorted((j,k)))]*(M[j]*d[k]+M[k]*d[j]+d[j]*d[k]))
    return rnd(root(a if p==2 else b,p)+bounded(err))
@cache
def theta(t):
    # First orientation, including observable weight
    return tuple(w*exp(qi*(h-t)+(Q-qi)*t)[1]for qi,w in zip(q,W))
def buffer(x):return rnd(abs(x)+F('1e-14'))
def upperabs(l,r):return max(abs(l),abs(r))
@cache
def bounds():
    # bound the small coefficient of prod X in E[K_t|X_t], and H^- at all intermediate states
    M=256
    totals=[Counter()for _ in legs]
    phi=F()
    old=theta(F(0)),theta(h)
    for n in range(1,M+1):
        v=F(n,M)*h
        new=theta(v),theta(h-v)
        tab={(i,j):tuple(sorted((old[i][j],new[i][j]))) for j in legs for i in range(2)}
        lo=sum(tab[0,j][0]-tab[1,j][1]for j in legs)
        hi=sum(tab[0,j][1]-tab[1,j][0]for j in legs)
        phi=max(phi,upperabs(lo,hi))
        for i in legs:
            j,k=(i+1)%3,(i+2)%3
            uv=tab[1,i]
            a=totals[i]
            for S in ((),(j,),(k,),tuple(sorted((j,k)))):
                low=-uv[1]+sum(tab[0,l][0]for l in (j,k)if l in S or not S) if len(S)!=2 else -uv[1]
                high=-uv[0]+sum(tab[0,l][1]for l in (j,k)if l in S or not S) if len(S)!=2 else -uv[0]
                a[S]=max(a[S],upperabs(low,high))
        old=new
    return buffer(phi),[{S:buffer(x)for S,x in A.items()}for A in totals]
@cache
def reverse(N,idx):
    t=h*idx/N
    phi,M=bounds()
    L=[exp(x*t)[0]for x in q]
    H=[{S:rnd(x/prod(L[j]for j in S))for S,x in A.items()}for A in M]
    h4=rung(H,t)
    return rnd(h4*(Dminus+2*P4)),rnd(h4*2*TA)
def conditional(N):
    # prefix dominates actual integrated H^- over every partial lag.
    phi,_=bounds()
    dt=h/N
    plain=phi*P2
    residual=F()
    yield plain,residual
    for i in range(1,N+1):
        d,r=reverse(N,i)
        plain+=dt*d
        residual+=dt*r
        yield plain,residual
def forward(t):
    damp=prices(t)[0]
    a=fixed(3)
    return [{S:rnd(x*damp[i]*prod(damp[j]for j in S))for S,x in L.items()}for i,L in enumerate(a)]
