"""Two distributional checks of the reverse decomposition, with no Monte Carlo."""
from fractions import Fraction as F
from itertools import product
from math import prod
from mpmath import mp

def finite():
    # Four-state chain with reversible passive, driven clockwise bias,
    # unequal occupancy, and a holding mass. Unit timestep.
    P=[[F(u,12) for u in row] for row in [[5,3,2,2],[3,4,4,1],[2,4,3,3],[2,1,3,6]]]
    H=[[F(u,12) for u in row] for row in [[5,5,1,1],[1,3,6,2],[1,1,4,6],[5,1,1,5]]]
    I=range(4)
    assert all(sum(P[i])==sum(H[i])==1 for i in I)
    assert all(P[i][j]==P[j][i] for i in I for j in I)
    assert prod(H[i][(i+1)%4] for i in I)!=prod(H[i][(i-1)%4] for i in I)
    laws=[[F(1,4)]*4]
    def advance(mu,K):return [sum(mu[i]*K[i][j] for i in I) for j in I]
    for i in range(12):laws.append(advance(laws[-1],H))
    rho=[[4*x for x in row] for row in laws]
    assert rho[1]!=rho[0]
    def adj(K,f):return [sum(a*b for a,b in zip(row,f)) for row in K]
    def Z(i,x,y):return rho[i][x]*H[x][y]/P[x][y]-rho[i+1][y]
    norm=lambda t:sum((x-1)**2 for x in rho[t])/4
    jumps=[]
    for i in range(12):
        for y in I:assert sum(P[y][x]*Z(i,x,y) for x in I)==0
        d=sum(rho[i][x]**2*(H[x][y]-P[x][y])**2/P[x][y] for x in I for y in I)/4
        assert sum(P[x][y]*Z(i,x,y)**2 for x in I for y in I)/4==norm(i)-norm(i+1)+d
        jumps.append(d)
    for i in range(3,10):
        assert (sum(rho[i][x]**2*H[x][y]**2/P[x][y]*H[y][z]**2/P[y][z]
                    for x in I for y in I for z in I)/4-1
                ==norm(i)+jumps[i]+jumps[i+1]+sum(
                    P[x][y]*Z(i,x,y)**2*(H[y][z]-P[y][z])**2/P[y][z]
                    for x in I for y in I for z in I)/4)

    U=[[1,2,-1,3],[0,-1,2,-1],[3,1,-2,-1]]
    V=[[a*b for a,b in zip(U[k-1],U[(k+1)%3])] for k in range(3)]
    a=[F(1,2),F(1,3),F(2,5)]
    b=[a[k-1]*a[(k+1)%3] for k in range(3)]
    t=[x**4-y**4 for x,y in zip(a,b)]
    c=[F(-1),F(2),(t[0]-2*t[1])/t[2]]
    assert sum(x*y for x,y in zip(t,c))==0
    def grad(K,a,f):return [u-a*v for u,v in zip(adj(K,f),f)]
    G,D,G0,D0=[[grad(K,d[k],f[k]) for k in range(3)] for K,d,f in [(H,b,V),(H,a,U),(P,b,V),(P,a,U)]]
    def obs(x,y):
        return sum(c[k]*(V[k][x]*U[k][y]-U[k][x]*V[k][y]) for k in range(3))
    def lag(z,r,j):
        return [sum(c[k]*(a[k]**(3-j)*b[k]**r*V[k][x]*D[k][z]
                         -b[k]**(3-j)*a[k]**r*U[k][x]*G[k][z]) for k in range(3)) for x in I]
    def static(y,z,r,j):
        return sum(c[k]*(a[k]**(3-j)*b[k]**r*G0[k][y]*D[k][z]
                        -b[k]**(3-j)*a[k]**r*D0[k][y]*G[k][z]) for k in range(3))
    trial=F(0);endpoint=F(0);mart=F(0)
    for n in (3,7):
        for p in product(I,repeat=5):
            endpoint+=laws[n][p[0]]*prod(H[x][y] for x,y in zip(p,p[1:]))*obs(p[0],p[-1])
        for j in I:
            exact=F(0)
            for p in product(I,repeat=1+j):
                exp=laws[n][p[0]]*prod(H[x][y] for x,y in zip(p,p[1:]))
                z=p[-1]
                val=lag(z,0,j)[p[0]]
                terms=lag(z,j,j)[z]
                for r in range(j):
                    ell=lag(z,r,j)
                    M=ell[p[r]]-adj(P,ell)[p[r+1]]
                    terms+=static(p[r+1],z,r,j)+M
                    exact+=exp*M
                assert val==terms
                trial+=exp*val
            new=F(0)
            for r in range(j):
                for p in product(I,repeat=1+j-r):
                    ell=lag(p[-1],r,j)
                    M=ell[p[0]]-adj(P,ell)[p[1]]
                    new+=P[p[0]][p[1]]/4*Z(n+r,p[0],p[1])*M*prod(H[x][y] for x,y in zip(p[1:],p[2:]))
            assert exact==new
            mart+=new
    assert trial==endpoint!=0 and mart!=0
    print('finite exact endpoint and reverse contribution, summed before normalization',trial,mart)

def gaussian():
    # Passive standard normal AR(1); one hidden and one visible real axis.
    # All inner products use Gaussian moment identities. No trajectories.
    mp.dps=80
    a=mp.mpf('.89')
    s=mp.sqrt(1-a*a)
    b=(mp.mpf('.07'),mp.mpf('.011'))
    means=lambda i:tuple(x*(1-a**i)/(1-a) for x in b)
    norm=lambda x:sum(t*t for t in x)
    spread=mp.exp(norm(b)/(s*s))
    upper=mp.mpf(0);projected=mp.mpf(0)
    for i in range(48,63):
        m=means(i)
        n=means(i+1)
        beta=tuple((a*y-x)/s for x,y in zip(m,n))
        # The same norm by forward and reverse Gaussian factorizations.
        v=mp.exp(norm(m))*spread-mp.exp(norm(n))
        q=mp.exp(norm(n))*mp.expm1(norm(beta))
        assert abs(v-q)<mp.mpf('1e-76')
        upper+=v
        projected+=v-beta[0]**2
        assert v>beta[0]**2
        for lag in range(3):
            z=means(i+1+lag)
            # E_H[(X_i-a X_{i+1}) X_{i+1+lag}] in visible axis.
            direct=a**(1+lag)+m[1]*z[1]-a*(a**lag+n[1]*z[1])
            reverse=-s*beta[1]*z[1]
            assert abs(direct-reverse)<mp.mpf('1e-76')
    # A stationary affine shift would cancel beta if the reversed passive
    # innovation were recentered at the shifted equilibrium, not before.
    assert projected>0 and projected<upper
    print('Gaussian analytic sum before and after removing hidden score',mp.nstr(upper,20),mp.nstr(projected,20))
if __name__=='__main__':finite();gaussian()
