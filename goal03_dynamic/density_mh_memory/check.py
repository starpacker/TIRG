"""Independent, exact rational, finite MH test of the conditional signed Gram."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import sys,json
here=Path(__file__).resolve().parent
I=range(4);Y=range(2);Z=tuple(product(Y,repeat=2))
def row(m):
    return [[F(v,sum(r)) for v in r]for r in m]
def mul(A,B):
    return [[sum(a*b for a,b in zip(r,c))for c in zip(*B)]for r in A]
def power(A,n):
    if n==1:return A
    if n%2:return mul(A,power(A,n-1))
    R=power(A,n//2)
    return mul(R,R)
def run():
    pi=[F(k,10)for k in (2,2,3,3)]
    prop=row([[0,3,7,1],[3,0,1,7],[1,4,0,6],[4,1,6,0]])
    active=row([[0,3,2,5],[4,0,5,1],[4,3,0,3],[2,2,6,0]])
    # use nonuniform circulation under the passive gate, including positive holds
    def kernel(q):
        M=[[q[i][j]*min(1,prop[j][i]*pi[j]/(prop[i][j]*pi[i])) if i!=j else F() for j in I]for i in I]
        for i in I:M[i][i]=1-sum(M[i])
        assert all(m[i]>0 for i,m in enumerate(M))
        return M
    P=kernel(prop)
    R=power(P,4)
    A=kernel(active)
    B=kernel([[active[i^1][j^1]for j in I]for i in I])
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i]for i,j in product(I,repeat=2))
    # Fixed symbol over all 64 transitions.
    em=[[F(8,10) if i//2==y else F(2,10) for y in Y]for i in I]
    def branch(K,rho,x,z):
        # Direct product in chronological order, retaining endpoint mass.
        a,b=z
        l=sum(rho[i]*em[i][b]*K[i][j]*em[j][a]*K[j][x]for i,j in product(I,repeat=2))/pi[x]
        r=sum(K[x][j]*em[j][a]*K[j][i]*em[i][b]for i,j in product(I,repeat=2))
        return l,r
    law={};gram=F();e2=F();h2=F();M2=F()
    for x in I:
        weights={z:branch(R,pi,x,z)[1]for z in Z}
        assert all(branch(R,pi,x,z)[0]==weights[z]for z in Z)
        T={}
        for s,K in ((1,A),(-1,B)):
            rho=mul([pi],power(K,48))[0]
            T[s]={z:tuple(u/weights[z]for u in branch(power(K,4),rho,x,z))for z in Z}
        rho={s:sum(weights[z]*T[s][z][0]for z in Z)for s in (-1,1)}
        d={}
        for z in Z:
            w={s:T[s][z][0]-rho[s]*T[s][z][1]for s in (-1,1)}
            d[z]=[(w[1]+w[-1])/2,(w[1]-w[-1])/2,(T[1][z][1]+T[-1][z][1])/2-1,(T[1][z][1]-T[-1][z][1])/2]
        assert all(sum(weights[z]*d[z][k]for z in Z)==0 for k in I)
        G=[[sum(weights[z]*d[z][i]*d[z][j]for z in Z)for j in I]for i in I]
        first={y:sum(weights[z]for z in Z if z[0]==y)for y in Y}
        cond={y:[sum(weights[z]*d[z][k]for z in Z if z[0]==y)/first[y]for k in I]for y in Y}
        for i,j in product(I,repeat=2):
            layer=sum(first[y]*cond[y][i]*cond[y][j]for y in Y)
            layer+=sum(weights[z]*(d[z][i]-cond[z[0]][i])*(d[z][j]-cond[z[0]][j])for z in Z)
            assert G[i][j]==layer
        half=(G[0][0]+sum(G[i][j]*G[i+2][j+2]-G[i][j+2]*G[j][i+2]for i,j in product(Y,repeat=2)))/2
        raw=F()
        for z,v in product(Z,repeat=2):
            f=sum(T[s][z][0]*T[s][v][1]for s in (-1,1))/2
            b=sum(T[s][v][0]*T[s][z][1]for s in (-1,1))/2
            w=d[z];r=d[v]
            assert f-b==w[0]-r[0]+sum(w[i]*r[i+2]-r[i]*w[i+2]for i in Y)
            raw+=weights[z]*weights[v]*(f-b)**2/4
            for a in Y:
                y=z[::-1]+(a,)+v
                u=pi[x]*weights[z]*weights[v]*em[x][a]
                law[y]=[a+b for a,b in zip(law.get(y,[F()]*3),(u,u*f,u*T[1][z][0]*T[1][v][1]))]
        assert raw==half
        gram+=pi[x]*half;e2+=pi[x]*G[0][0];h2+=pi[x]*G[1][1];M2+=pi[x]*G[1][1]**2
    assert all(w==r and b==law[z[::-1]][0]for z,(b,w,r)in law.items())
    assert all(sum(t)==1 for t in zip(*law.values()))
    obs=sum((w-law[z[::-1]][1])**2/(4*b)for z,(b,w,_)in law.items())
    assert 0<obs<gram
    return {k:[str(v.numerator),str(v.denominator),float(v)]for k,v in dict(projected=obs,revealed=gram,Q=e2,H=h2,K2=M2).items()}
if __name__=='__main__':
    data=run()
    print({k:v[2]for k,v in data.items()})
    out=here/'checked.json'
    if '--write'in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
