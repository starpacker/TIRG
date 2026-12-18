"""Wick covariance matrix by shells and fourth moments of the isolated modes."""
from weights import *
shell=sorted(set(Q))
@lru_cache(None)
def matrix():
    L=lcm(*(5*q+3 for q in Q))
    r=[5*L//(5*q+3) for q in Q]
    I={v:i for i,v in enumerate(S)}
    ix={k:i for i,k in enumerate(shell)}
    m=len(shell)
    def add(x,y):return tuple(a+b for a,b in zip(x,y))
    def space(k):return ix[Q[I[k]]] if k in I else -1
    P=[[space(add(x,y)) for x in S] for y in S]
    c=[[-9*sum(x*y for x,y in zip(i,j)) for i in S] for j in S]
    t=[[0]*m for _ in S]
    for i,j in product(range(n),repeat=2):
        h=P[i][j]
        if h>=0:t[i][h]+=r[i]*r[j]*c[i][j]**2
    mean=[sum(z[g] for z in t) for g in range(m)]
    var=[[12*sum(z[g]*z[h] for z in t) for h in range(m)] for g in range(m)]
    for i,j,k in combinations_with_replacement(range(n),3):
        l=I.get(tuple(-x-y-z for x,y,z in zip(S[i],S[j],S[k])),-1)
        if l<k:continue
        u=24
        for z in Counter((i,j,k,l)).values():u//=factorial(z)
        u*=r[i]*r[j]*r[k]*r[l]
        g=[(P[i][j],c[i][j]*c[k][l]),(P[i][k],c[i][k]*c[j][l]),(P[i][l],c[i][l]*c[j][k])]
        for p,x in g:
            if p<0:continue
            for q,y in g:
                if q>=0:var[p][q]+=u*x*y
    b=5000000*L*L
    return [F(2*z,b) for z in mean],[[F(8*t,3*b*b) for t in z] for z in var]
def operate(w):
    mean,var=matrix()
    y=[w[Q.index(k)] for k in shell]
    assert all(a==y[shell.index(b)] for a,b in zip(w,Q))
    return sum(a*b for a,b in zip(y,mean)),sum(a*b*c for a,row in zip(y,var) for b,c in zip(y,row))
if __name__=='__main__':
    for w in [[F(1)]*n,[q*q for q in A]]:
        assert operate(w)==variance(w)
    print('two scalar Wick cross-checks exact')
